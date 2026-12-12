"""Reproducible normalization stress test using the runner's actual R fitter."""
import argparse
from pathlib import Path
import sys
import tempfile

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from run_epigenomics import ENGINE, METHODS, execute

SIMULATION = r"""
args <- commandArgs(trailingOnly=TRUE)
set.seed(87121)
n <- 1000L
group <- rep(0:1, each=6)
design <- model.matrix(~group)
rownames(design) <- paste0("S",1:12)
simulate <- function(depth, effect, center=0.5) {
    mean <- 2^runif(n, 5, 9)
    mu <- outer(mean,depth)*2^outer(effect,group-center)
    matrix(rnbinom(length(mu),mu=mu,size=20),n,dimnames=list(paste0("P",1:n),rownames(design)))
}
records <- list()
for (replicate in seq_len(as.integer(args[1]))) {
    depth <- exp(rnorm(12,0,0.2))
    bins <- simulate(depth, numeric(n))
    for (scenario in c("symmetric","asymmetric","baseline_balanced")) {
        # Match effect magnitudes and prevalence. The third arm changes the abundance anchor.
        effect <- c(rep(1.5,300),rep(if (scenario!="asymmetric") -1.5 else 1.5,300),rep(0,400))
        x <- simulate(depth,effect,if (scenario=="baseline_balanced") 0 else 0.5)
        for (method in args[-1]) {
            fit <- fit_peaks(x,design,method,bins,need_se=FALSE)
            for (engine in c("primary","voom")) {
                tab <- fit[[engine]]
                hit <- tab$padj < 0.05
                false <- sum(hit & effect==0)
                records[[length(records)+1]] <- data.frame(replicate,scenario,method,engine,
                    discoveries=sum(hit),false,false_down=sum(hit & effect==0 & tab$log2FoldChange<0),
                    fdp=false/max(1,sum(hit)),power=sum(hit & effect!=0 & sign(tab$log2FoldChange)==sign(effect))/600,
                    null_shift=median(tab$log2FoldChange[effect==0]))
            }
        }
    }
}
write.csv(do.call(rbind,records),"replicates.csv", row.names=FALSE)
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replicates", type=int, default=20)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if args.replicates < (20 if args.verify else 2):
        parser.error("Use >=2 replicates for a smoke test or >=20 for verification")
    with tempfile.TemporaryDirectory(prefix="peak-calibration-") as tmp:
        folder = Path(tmp)
        script = folder / "simulate.R"
        script.write_text(ENGINE + SIMULATION)
        execute(script, folder, args.replicates, *METHODS)
        data = pd.read_csv(folder / "replicates.csv")
    counts = data.groupby(["scenario", "method", "engine"]).replicate.nunique()
    if len(counts) != 3 * len(METHODS) * 2 or not (counts == args.replicates).all() or data.isna().any().any():
        raise SystemExit("Incomplete simulation results")
    summary = data.groupby(["scenario", "method", "engine"]).agg(
        fdr=("fdp", "mean"), mcse=("fdp", "sem"), power=("power", "mean"),
        null_shift=("null_shift", "mean"), false_down=("false_down", "mean"))
    print(summary.round(4).to_string())
    if args.output:
        args.output.mkdir(parents=True, exist_ok=False)
        data.to_csv(args.output / "replicates.csv", index=False)
        summary.to_csv(args.output / "summary.csv")
    if args.verify:
        for (scenario, method, engine), row in summary.iterrows():
            if scenario == "baseline_balanced" and method == "cyclic_loess":
                if not row.fdr > .05:
                    raise SystemExit("Failed to expose intensity-dependent loess bias")
            elif scenario != "asymmetric" or method.startswith("background_"):
                if not (row.fdr < .05 and row.power > .8):
                    raise SystemExit(f"Calibration failed for {scenario} {method} {engine}")
            elif not (row.fdr > .05 and row.null_shift < 0):
                raise SystemExit(f"Failed to expose peak-only bias for {method} {engine}")
        print("PASS stable-reference FDR and power, symmetric controls and asymmetric failure controls")


if __name__ == "__main__":
    main()
