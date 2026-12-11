# Extract matrix data from the exact pinned airway 1.22.0 archive.
# Reading the serialized slots avoids installing Bioconductor just for extraction.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
env <- new.env(parent = emptyenv())
stopifnot(identical(load(args[1], envir = env), "gse"))
gse <- env$gse
assays <- attr(attr(attr(gse, "assays"), "data"), "listData")
source <- assays[["counts"]]
abundance <- assays[["abundance"]]
effective_length <- assays[["length"]]
samples <- attr(attr(gse, "colData"), "listData")
stopifnot(identical(dim(source), c(58294L, 8L)),
          identical(dimnames(abundance), dimnames(source)),
          identical(dimnames(effective_length), dimnames(source)),
          all(is.finite(source)), all(source >= 0),
          all(is.finite(abundance)), all(abundance >= 0),
          all(is.finite(effective_length)), all(effective_length > 0),
          identical(as.character(samples[["names"]]), colnames(source)))

# tximport lengthScaledTPM formula: TPM times mean effective length, then
# rescale each sample to its original total and round for the count model.
# https://bioconductor.org/packages/release/bioc/vignettes/tximport/inst/doc/tximport.html
weighted <- abundance * rowMeans(effective_length)
stopifnot(all(colSums(weighted) > 0))
model_counts <- round(sweep(weighted, 2, colSums(source) / colSums(weighted), "*"))
metadata <- data.frame(sample_id = colnames(source),
                       donor = as.character(samples[["donor"]]),
                       condition = as.character(samples[["condition"]]))
stopifnot(identical(dim(table(metadata$donor, metadata$condition)), c(4L, 2L)),
          all(table(metadata$donor, metadata$condition) == 1L))
write.csv(source, file.path(args[2], "salmon_gene_estimates.csv"))
write.csv(abundance, file.path(args[2], "salmon_gene_tpm.csv"))
write.csv(data.frame(mean_effective_length = rowMeans(effective_length)),
          file.path(args[2], "mean_effective_length.csv"))
write.csv(model_counts, file.path(args[2], "length_scaled_counts.csv"))
write.csv(metadata, file.path(args[2], "samples.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(args[2], "R_session.txt"))
