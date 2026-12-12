#!/usr/bin/env python3
"""Replay the two 140-group stress cases, then estimate FDR on independent balanced simulations."""
import argparse
from pathlib import Path
import subprocess
import sys
import tempfile

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from run_proteomics import R_METHODS, ingest, samples
from synthetic import generate


def inputs(work):
    for fmt in ("diann-report", "maxquant"):
        for dropout in (True, False):
            name = fmt if dropout else fmt + "-complete"
            folder = work / name
            cfg, source = generate(folder, fmt, peptides=True, dropout=dropout)
            source.rename(folder / "source.tsv")
            raw, _, _ = ingest(folder, samples(folder / "samples.csv", cfg), cfg)
            raw.to_csv(work / (name + ".csv"))


SIM = r"""
args <- commandArgs(TRUE)
.libPaths(c(args[1], .Library))
library(limma)
nrep <- as.integer(args[2])
output <- args[3]
condition <- rep(c("control","treated"), each=3)
unit <- factor(rep(1:3,2))
m <- data.frame(condition=condition)
cfg <- list(contrast=list(numerator="treated",denominator="control"))
decision <- list(filter=list(min_per_group=2, min_completeness=.66))
""" + R_METHODS + r"""
read_matrix <- function(name) {
    x <- as.matrix(read.csv(paste0(name,".csv"),row.names=1))
    x[x==0] <- NA
    log2(x)
}

# All contrasts use treated minus control. Sign is checked against the planted effects.
evaluate <- function(z, truth, norm, impute, trend) {
    decision$normalization <<- norm
    decision$imputation <<- impute
    y <- if (norm=="raw") z else censor(normalize(z))
    f <- moderated_fit(y, trend)
    j <- ncol(design)
    p <- f$p.value[,j]
    stopifnot(all(is.finite(p)))
    bh <- p.adjust(p, "BH")
    hit <- bh < .05
    null <- truth==0
    low <- rowMeans(z, na.rm=TRUE) <= median(rowMeans(z[null,,drop=FALSE],na.rm=TRUE))
    fp <- hit & null
    beta <- f$coefficients[,j]
    detail <- data.frame(feature_id=rownames(z), log2FC=beta, mean_intensity=rowMeans(y,na.rm=TRUE),
                         padj=bh, missing=rowSums(is.na(z)))
    stats <- data.frame(norm, impute, trend, tested=nrow(z), discoveries=sum(hit),
                        false=sum(fp), positive_false=sum(fp & beta>0), false_with_NA=sum(fp & !complete.cases(z)),
                        fdp=sum(fp)/max(1,sum(hit)), power=sum(hit & !null)/max(1,sum(!null)),
                        mean_null_lfc=mean(beta[null]), low_null_p05=mean(p[null & low]<.05),
                        high_null_p05=mean(p[null & !low]<.05))
    list(stats=stats, detail=detail[fp,,drop=FALSE])
}

stress <- fps <- list()
for (fmt in c("diann-report","maxquant")) {
    paired <- fmt=="diann-report"
    design <- if (paired) model.matrix(~unit+condition) else model.matrix(~condition)
    raw <- read_matrix(fmt)
    all_obs <- read_matrix(paste0(fmt,"-complete"))
    stopifnot(isTRUE(all.equal(raw[is.finite(raw)],all_obs[is.finite(raw)])))
    keep <- eligible(raw)
    truth <- c(rep(2,8), rep(-2,8), rep(0,124))[keep]
    orig <- if (paired) "median" else "quantile"
    imp <- if (paired) "none" else "left_censored"
    for (scenario in c("original","restored","no_spikes")) {
        # Fixed protein universe. Knock out planted shifts without changing the observation mask.
        z <- if (scenario=="restored") all_obs[keep,] else raw[keep,]
        if (scenario=="no_spikes") z[,4:6] <- z[,4:6]-truth
        target <- if (scenario=="no_spikes") truth*0 else truth
        for (norm in c("raw","median_ratio","median","quantile")) {
            for (impute in if (norm==orig && !paired) c("left_censored","none") else "none") {
                for (trend in c(FALSE, TRUE)) {
                    res <- evaluate(z,target,norm,impute,trend)
                    stress[[length(stress)+1]] <- data.frame(fmt,scenario,res$stats)
                    if (scenario=="original" && norm==orig && impute==imp && !trend)
                        fps[[fmt]] <- data.frame(fmt,res$detail)
                }
            }
        }
    }
}
save_csv <- function(x, name) write.csv(x,file.path(output,name),row.names=FALSE)
save_csv(do.call(rbind,stress),"ablation.csv")
save_csv(do.call(rbind,fps),"false_positives.csv")

# Independent seeds, 800 proteins, 40 up and 40 down spread evenly over the intensity range.
# Use the same draws across methods. No single imputation in this benchmark.
runs <- list()
for (paired in c(FALSE,TRUE)) {
    design <- if (paired) model.matrix(~unit+condition) else model.matrix(~condition)
    for (i in seq_len(nrep)) {
        seed <- 840000L + i + 100000L*paired
        set.seed(seed)
        mu <- runif(800,14,24)
        mu[1:80] <- rep(seq(17.5,22.5,length.out=40),2)
        truth <- c(rep(1.2,40),rep(-1.2,40),rep(0,720))
        # Protein-level variance varies with abundance. Each sample has an independent loading shift.
        sd_i <- .16 + .28*plogis(18-mu)
        z <- mu + matrix(rnorm(4800),800,6)*sd_i
        if (paired) z <- z + matrix(rnorm(2400,sd=.2),800,3)[,rep(1:3,2)]
        z[,4:6] <- z[,4:6] + truth
        z <- sweep(z,2,rnorm(6,sd=.12),"+")
        rownames(z) <- seq_len(nrow(z))
        missing <- z + matrix(rnorm(4800),800,6) < 15.5
        for (dropout in c(FALSE,TRUE)) {
            x <- z
            if (dropout) x[missing] <- NA
            keep <- eligible(x)
            for (trend in c(FALSE, TRUE)) {
                res <- evaluate(x[keep,],truth[keep],"median_ratio","none",trend)
                runs[[length(runs)+1]] <- data.frame(seed,paired,dropout,res$stats)
            }
        }
    }
}
save_csv(do.call(rbind,runs),"replicates.csv")
writeLines(capture.output(sessionInfo()),file.path(output,"session.txt"))
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--replicates", type=int, default=200)
    args = parser.parse_args()
    if not 2 <= args.replicates <= 10000:
        parser.error("Use 2 to 10000 independent repeats per design")
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    with tempfile.TemporaryDirectory() as work:
        inputs(Path(work))
        subprocess.run(["Rscript", "--vanilla", "-", ROOT / ".geo-qc/R-library", str(args.replicates), out],
                       input=SIM, cwd=work, text=True, check=True)
    fp = pd.read_csv(out / "false_positives.csv")
    print(fp.to_string(index=False, formatters={"log2FC": "{:+.5f}".format}))
    runs = pd.read_csv(out / "replicates.csv")
    stats = runs.groupby(["paired", "dropout", "trend"]).agg(
        n=("seed", "size"), empirical_fdr=("fdp", "mean"), mcse=("fdp", "sem"),
        power=("power", "mean"), low_null_p05=("low_null_p05", "mean"),
        high_null_p05=("high_null_p05", "mean"))
    stats.to_csv(out / "summary.csv")
    print(stats.round(5).to_string())


if __name__ == "__main__":
    main()
