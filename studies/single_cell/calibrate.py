#!/usr/bin/env python3
"""Calibrate the actual Wave 2A fits on independent synthetic experiments."""
import argparse
from importlib.metadata import version
import json
from pathlib import Path
import shutil
import sys
import tempfile

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse, stats
from scipy.io import mmread
from sklearn.cluster import SpectralClustering
from sklearn.metrics import adjusted_rand_score

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from run_sc import D, OUT, fit_rna, pseudobulk, run_r, save

CFG = {"batch": False, "contrast": {"numerator": "treated", "denominator": "control"}}
N_GENES, N_SHIFT = 240, 24
SCENARIOS = ("balanced", "5x", "ambient", "5x+ambient")


def workspace(root, cfg):
    (root / D).mkdir(parents=True)
    (root / OUT / "scripts").mkdir(parents=True)
    shutil.copyfile(Path(__file__).with_name("model.R"), root / OUT / "scripts/model.R")
    save(root / D / "sc_config.json", cfg)


def rna_draw(seed, n, scenario):
    """One annotated type. Donor random effects are shared by all its cells."""
    rng = np.random.default_rng(seed)
    baseline = rng.lognormal(-.7, 1, N_GENES)
    effect = np.zeros(N_GENES)
    effect[:N_SHIFT] = np.tile([1.3, -1.3], N_SHIFT // 2)
    donor_fc = rng.lognormal(0, .28, (2*n, N_GENES))
    loading = rng.lognormal(0, .15, 2*n)
    counts, ids, conditions = [], [], []
    for i in range(2*n):
        size = 80
        if "5x" in scenario:
            size = [32, 160, 48, 80][i % n]
        mu = baseline * donor_fc[i] * loading[i] * 2**(effect * (i >= n))
        cell_scale = rng.lognormal(0, .42, (size, 1))
        x = rng.poisson(mu * cell_scale)
        if "ambient" in scenario:
            # Independent of condition. Add shared soup after sparse capture.
            x[rng.random(x.shape) < .45 / (1 + x)] = 0
            x += rng.poisson(baseline * rng.uniform(.12, .48), x.shape)
        counts.append(x)
        ids.extend([f"D{i}"] * size)
        conditions.extend(["treated" if i >= n else "control"] * size)
    obs = pd.DataFrame(dict(donor=ids, condition=conditions, cell_type="T"),
                       index=[f"c{i}" for i in range(len(ids))])
    return ad.AnnData(sparse.csr_matrix(np.vstack(counts)), obs=obs), effect


def benchmark_rna(tmp, out, seed, reps):
    rows = []
    cfg = dict(CFG, modality="scrna")
    for n in (3, 4):
        for j, scenario in enumerate(SCENARIOS):
            root = tmp / f"rna-{n}-{j}"
            workspace(root, cfg)
            results = root / OUT
            jobs = []
            for i in range(reps):
                draw = seed + (n*10 + j)*10000 + i
                data, truth = rna_draw(draw, n, scenario)
                groups, _ = pseudobulk(data, cfg, results)
                original, *rest = groups[0]
                tag = f"experiment_{i}"
                (results / original).rename(results / tag)
                jobs.append((draw, truth, (tag, *rest)))
            # Batch independent edgeR fits in one R process without pooling dispersions.
            run_r(root, cfg, [job[2] for job in jobs], None, None)
            shutil.copyfile(results / "R_session.txt", out / "rna_session.txt")
            for draw, truth, group in jobs:
                de, notes = fit_rna(group, cfg, results)
                target = truth[de.feature_id.astype(int)]
                for method, prefix in [("PyDESeq2", ""), ("edgeR", "edgeR_")]:
                    hit = de[prefix+"padj"].to_numpy() < .05
                    null = target == 0
                    fp = int((hit & null).sum())
                    wrong = hit & ~null & (np.sign(de[prefix+"log2FoldChange"]) != np.sign(target))
                    rows.append(dict(n=n, scenario=scenario, seed=draw, method=method,
                                     df=group[-1], tested=de[prefix+"padj"].count(), hits=hit.sum(),
                                     false=fp, wrong_direction=wrong.sum(), fdp=fp/max(1, hit.sum()),
                                     power=(hit & ~null).sum()/N_SHIFT,
                                     trend_fallback=method == "PyDESeq2" and any("mean-based" in w for w in notes)))
            pd.DataFrame(rows).to_csv(out / "rna_replicates.csv", index=False)
            print(f"RNA n={n} {scenario} complete", flush=True)
    summary = pd.DataFrame(rows).groupby(["n", "scenario", "method"], sort=False).agg(
        reps=("seed", "size"), hits=("hits", "sum"), false=("false", "sum"),
        fdr=("fdp", "mean"), mcse=("fdp", "sem"), power=("power", "mean"),
        wrong_direction=("wrong_direction", "sum"), fallbacks=("trend_fallback", "sum"))
    summary.to_csv(out / "rna_summary.csv")
    print(summary.round(4).to_string(), flush=True)


def cite_draw(seed):
    rng = np.random.default_rng(seed)
    donors = np.repeat(np.arange(8), 60)
    labels = np.tile([0, 1], 240)
    cells = [f"cell{i}" for i in range(len(labels))]
    rna_rate = rng.lognormal(-.55, .8, 160) * rng.lognormal(0, .25, (8, 160))[donors]
    rna_rate[:, :10] *= np.where(labels[:, None] == np.arange(10) % 2, 1.65, 1.)
    rna = ad.AnnData(sparse.csr_matrix(rng.poisson(rna_rate)), obs=pd.DataFrame(index=cells))
    panel = [f"surface{i}" for i in range(36)] + [f"IgG{i}" for i in range(4)]
    ambient = rng.uniform(2, 10, len(panel))
    load = rng.lognormal(0, .65, len(cells))
    bg = rng.poisson(ambient * rng.lognormal(0, .65, (300, 1)))
    signal = np.zeros((len(cells), len(panel)))
    signal[:, :8] = (labels[:, None] == np.arange(8) % 2) * np.tile([6., 6., 10., 10.], 2)
    signal[:, 8:36] = 2.
    signal *= rng.lognormal(0, .22, (8, len(panel)))[donors]
    raw = rng.poisson(ambient * load[:, None] + signal)
    var = pd.DataFrame(index=panel)
    prot = ad.AnnData(sparse.csr_matrix(raw), obs=pd.DataFrame(index=cells), var=var)
    empty = ad.AnnData(bg, var=var.copy())
    return rna, prot, empty, donors, labels, load


def ambient_rho(x, load):
    # Background-only and constant-signal proteins. Compare scales by ranks.
    return np.mean([abs(stats.spearmanr(col, load).statistic) for col in x[:, 8:].T])


def score_adt(results, prot, donors, labels, load, seed):
    data = pd.read_csv(results / "adt_normalized.csv", index_col=0)
    weights = pd.read_csv(results / "wnn_weights.csv", index_col=0)
    if not (data.index.equals(prot.obs_names) and weights.index.equals(data.index)
            and data.columns.equals(prot.var_names)):
        raise ValueError("Mismatched ADT or WNN identifiers")
    z = data.to_numpy()
    # Paired type differences, one difference per donor. No cell-level p-values.
    means = [np.stack([z[(donors == d) & (labels == k)].mean(0) for d in range(8)]) for k in (0, 1)]
    p = stats.ttest_rel(means[1], means[0]).pvalue
    hit = stats.false_discovery_control(p) < .05
    graph = mmread(results / "wnn_graph.mtx").tocsr()
    graph.setdiag(0)
    graph.eliminate_zeros()
    i, j = graph.nonzero()
    purity = np.average(labels[i] == labels[j], weights=graph.data)
    clusters = SpectralClustering(n_clusters=2, affinity="precomputed", random_state=seed,
                                  assign_labels="cluster_qr").fit_predict(graph)
    before, after = ambient_rho(prot.X.toarray(), load), ambient_rho(z, load)
    return dict(signal=hit[:8].sum(), null=hit[8:36].sum(), isotype=hit[36:].sum(),
                raw_rho=before, residual_rho=after, suppression=1-after/before,
                purity=purity, ari=adjusted_rand_score(labels, clusters),
                adt_weight=weights["ADT.weight"].median())


def benchmark_adt(tmp, out, seed, repeats):
    rows = []
    for i in range(repeats):
        draw = seed + 900000 + i
        rna, prot, empty, donors, labels, load = cite_draw(draw)
        for method in ("dsb", "CLR"):
            root = tmp / f"{method}-{i}"
            cfg = dict(CFG, modality="citeseq", isotypes=prot.var_names[-4:].tolist(),
                       background="empty.h5ad" if method == "dsb" else None)
            workspace(root, cfg)
            if cfg["background"]:
                empty.write_h5ad(root / D / cfg["background"])
            run_r(root, cfg, [], rna, prot)
            metrics = score_adt(root / OUT, prot, donors, labels, load, draw)
            rows.append(dict(seed=draw, method=method, **metrics))
            shutil.copyfile(root / OUT / "R_session.txt", out / f"{method}_session.txt")
            pd.DataFrame(rows).to_csv(out / "adt_replicates.csv", index=False)
            print(f"ADT {draw} {method} complete", flush=True)
    summary = pd.DataFrame(rows).groupby("method").agg(
        reps=("seed", "size"), signal=("signal", "sum"), null=("null", "sum"), isotype=("isotype", "sum"),
        raw_rho=("raw_rho", "mean"), residual_rho=("residual_rho", "mean"), suppression=("suppression", "mean"),
        purity=("purity", "mean"), ari=("ari", "mean"), adt_weight=("adt_weight", "mean"))
    summary.to_csv(out / "adt_summary.csv")
    print(summary.round(4).to_string())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="Fresh output directory")
    parser.add_argument("--seed", type=int, default=74291)
    parser.add_argument("--replicates", type=int, default=50)
    parser.add_argument("--adt-replicates", type=int, default=12)
    parser.add_argument("--quick", action="store_true", help="Two RNA replicates per design and one ADT pair")
    args = parser.parse_args()
    if args.quick:
        args.replicates, args.adt_replicates = 2, 1
    if not (2 <= args.replicates <= 1000 and 1 <= args.adt_replicates <= 1000 and 0 <= args.seed < 2**31):
        parser.error("Use 2-1000 RNA and 1-1000 ADT repeats and a nonnegative 31-bit seed")
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    save(out / "parameters.json", {**vars(args), "out": str(out), "python": sys.version,
         "versions": {p: version(p) for p in ("pydeseq2", "numpy", "scipy", "pandas", "scikit-learn")}})
    with tempfile.TemporaryDirectory(prefix="sc-calibration-") as work:
        benchmark_rna(Path(work), out, args.seed, args.replicates)
        benchmark_adt(Path(work), out, args.seed, args.adt_replicates)


if __name__ == "__main__":
    main()
