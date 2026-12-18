# Run inside the study directory. Input names are data, never R expressions.
args <- commandArgs(TRUE)
.libPaths(c(args[1], .libPaths()))
suppressPackageStartupMessages(library(edgeR))
set.seed(1729)
options(digits=17)
cfg <- jsonlite::read_json("01_download/sc_config.json", simplifyVector=TRUE)
out <- "04_results"
read_text <- function(path) read.csv(path, check.names=FALSE, colClasses="character", na.strings=NULL)
for (tag in args[-(1:2)]) {
    folder <- file.path(out, tag)
    tab <- read_text(file.path(folder, "counts.csv"))
    m <- read_text(file.path(folder, "donors.csv"))
    x <- as.matrix(tab[, -1, drop=FALSE])
    storage.mode(x) <- "double"
    rownames(x) <- tab[[1]]
    stopifnot(identical(colnames(x), m$donor), !anyDuplicated(m$donor), min(table(m$condition)) >= 2)
    m$treated <- as.integer(m$condition == cfg$contrast$numerator)
    design <- if (cfg$batch && length(unique(m$batch)) > 1) model.matrix(~batch+treated, m) else model.matrix(~treated, m)
    stopifnot(qr(design)$rank == ncol(design), nrow(design) > ncol(design))
    y <- calcNormFactors(DGEList(counts=x), method="TMM")
    y <- estimateDisp(y, design, robust=TRUE)
    fit <- glmQLFit(y, design, robust=TRUE)
    test <- glmQLFTest(fit, coef="treated")$table
    result <- data.frame(feature_id=rownames(test), log2FoldChange=test$logFC, pvalue=test$PValue,
                         padj=p.adjust(test$PValue, "BH"), residual_df=nrow(design)-ncol(design))
    stopifnot(all(is.finite(as.matrix(result[,-1]))))
    write.csv(result, file.path(folder, "edgeR.csv"), row.names=FALSE)
}

if (cfg$modality == "citeseq") {
    suppressPackageStartupMessages(library(Seurat))
    stopifnot(packageVersion("Seurat") == "5.2.1")
    tmp <- args[2]
    read_mat <- function(name) as(Matrix::readMM(file.path(tmp, name)), "CsparseMatrix")
    rna <- read_mat("rna.mtx")
    adt <- as.matrix(read_mat("adt.mtx"))
    names <- jsonlite::read_json(file.path(tmp, "ids.json"), simplifyVector=TRUE)
    # Stable surrogate feature IDs avoid Seurat rewriting underscores and pipes.
    dimnames(rna) <- list(paste0("g", seq_len(nrow(rna))), names$cells)
    dimnames(adt) <- list(names$proteins, names$cells)
    iso <- unlist(cfg$isotypes)
    if (!is.null(cfg$background)) {
        bg <- as.matrix(read_mat("bg.mtx"))
        rownames(bg) <- names$proteins
        stopifnot(all(apply(bg, 1, sd) > 0))
        z <- dsb::DSBNormalizeProtein(adt, bg, denoise.counts=TRUE, fast.km=TRUE,
                 use.isotype.control=length(iso)>0, isotype.control.name.vec=iso)
    } else {
        z <- as.matrix(NormalizeData(adt, normalization.method="CLR", margin=2, verbose=FALSE))
    }
    stopifnot(all(is.finite(z)), identical(dimnames(z),dimnames(adt)))
    # Isotype controls inform normalization only. Drop them before any output is written, so none can reach the
    # donor-level ADT views.
    target <- !(rownames(adt) %in% iso)
    write.csv(data.frame(cell_id=names$cells, t(z[target,,drop=FALSE]), check.names=FALSE),
              file.path(out, "adt_normalized.csv"), row.names=FALSE)
    keep <- target & apply(z, 1, sd) > 0
    stopifnot(sum(keep)>=3, ncol(rna)>10)
    adt <- adt[keep,,drop=FALSE]
    z <- z[keep,,drop=FALSE]
    rownames(z) <- rownames(adt) <- paste0("p", seq_len(nrow(z)))
    obj <- CreateSeuratObject(rna)
    obj <- NormalizeData(obj, verbose=FALSE)
    obj <- FindVariableFeatures(obj, nfeatures=min(2000L, nrow(rna)), verbose=FALSE)
    obj <- ScaleData(obj, verbose=FALSE)
    npc <- min(30L, length(VariableFeatures(obj))-1L, ncol(obj)-1L)
    obj <- RunPCA(obj, npcs=npc, seed.use=1729, verbose=FALSE)
    obj[["ADT"]] <- CreateAssayObject(counts=adt)
    obj <- SetAssayData(obj, assay="ADT", layer="data", new.data=z)
    obj <- ScaleData(obj, assay="ADT", features=rownames(z), verbose=FALSE)
    obj <- RunPCA(obj, assay="ADT", features=rownames(z), reduction.name="apca", reduction.key="APC_",
                  npcs=min(15L,nrow(z)-1L,ncol(obj)-1L), approx=FALSE, seed.use=1729, verbose=FALSE)
    dims <- lapply(c("pca","apca"), function(k) seq_len(ncol(Embeddings(obj,k))))
    obj <- FindMultiModalNeighbors(obj, reduction.list=list("pca","apca"), dims.list=dims,
             k.nn=min(20L, floor(ncol(obj)/3)), knn.range=min(200L,ncol(obj)-1L),
             modality.weight.name=c("RNA.weight","ADT.weight"), verbose=FALSE)
    weights <- obj[[]][,c("RNA.weight","ADT.weight")]
    stopifnot(identical(rownames(weights), names$cells), all(is.finite(as.matrix(weights))),
              all(abs(rowSums(weights)-1)<1e-6), length(obj[["wsnn"]]@x)>0)
    write.csv(data.frame(cell_id=names$cells, weights), file.path(out,"wnn_weights.csv"), row.names=FALSE)
    Matrix::writeMM(obj[["wsnn"]], file.path(out,"wnn_graph.mtx"))
}
writeLines(capture.output(sessionInfo()),file.path(out,"R_session.txt"))
