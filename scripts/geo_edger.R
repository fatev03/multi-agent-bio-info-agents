args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 7L)
locks <- read.delim(args[7], stringsAsFactors = FALSE)
if (!identical(as.character(getRversion()), "4.3.2")) stop("Requires pinned R 4.3.2")
for (i in seq_len(nrow(locks))) {
    package <- locks$package[i]
    if (!requireNamespace(package, quietly = TRUE) ||
        as.character(packageVersion(package)) != locks$version[i]) {
        stop("Incorrect or missing pinned package: ", package)
    }
}
suppressPackageStartupMessages(library(edgeR))

matrix <- read.csv(args[1], check.names = FALSE, colClasses = c(feature_id = "character"))
features <- matrix$feature_id
matrix$feature_id <- NULL
counts <- as.matrix(matrix)
rownames(counts) <- features
samples <- read.csv(args[2], check.names = FALSE, colClasses = "character")
stopifnot(identical(colnames(counts), samples$sample_id),
          !anyDuplicated(features), all(is.finite(counts)), all(counts >= 0),
          all(counts == round(counts)))
samples$condition <- relevel(factor(samples$condition), ref = args[6])
design <- model.matrix(as.formula(args[4]), samples)
coef <- match(paste0("condition", args[5]), colnames(design))
stopifnot(!is.na(coef), qr(design)$rank == ncol(design), nrow(design) > ncol(design))

counts <- DGEList(counts)
counts <- calcNormFactors(counts, method = "TMM")
counts <- estimateDisp(counts, design, robust = TRUE)
fit <- glmQLFit(counts, design, robust = TRUE, legacy = TRUE)
test <- glmQLFTest(fit, coef = coef)
out <- data.frame(feature_id = rownames(test$table), log2FoldChange = test$table$logFC,
                  logCPM = test$table$logCPM, F = test$table$F, pvalue = test$table$PValue,
                  padj = p.adjust(test$table$PValue, method = "BH"))
dest <- args[3]
write.csv(out, file.path(dest, "edger_results.csv"), row.names = FALSE)
write.csv(data.frame(sample_id = rownames(counts$samples),
                     filtered_library_size = counts$samples$lib.size,
                     tmm_factor = counts$samples$norm.factors,
                     effective_library_size = with(counts$samples, lib.size * norm.factors)),
          file.path(dest, "edger_normalization.csv"), row.names = FALSE)
writeLines(c(sprintf("Method: TMM, robust legacy quasi-likelihood, BH; %s vs %s", args[5], args[6]),
             capture.output(sessionInfo())),
           file.path(dest, "edger_session.txt"))
