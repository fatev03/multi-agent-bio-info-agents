# Inputs are numeric arrays. Donor order and the actual contrast column
# are shared with PyDESeq2 and the zero-support screen.
args <- commandArgs(TRUE)
.libPaths(c(args[1], .libPaths()))
suppressPackageStartupMessages(library(edgeR))
stopifnot(packageVersion("edgeR") == "4.0.16", packageVersion("limma") == "3.58.1")
set.seed(1729)
options(digits=17)
tmp <- args[2]
read_matrix <- function(path) {
    tab <- read.csv(path, check.names=FALSE, na.strings=NULL, colClasses="character")
    x <- as.matrix(tab[,-1,drop=FALSE])
    storage.mode(x) <- "double"
    rownames(x) <- tab[[1]]
    stopifnot(all(is.finite(x)))
    x
}
for (folder in args[-(1:2)]) {
    design <- read_matrix(file.path(folder,"design.csv"))
    stopifnot(qr(design)$rank == ncol(design), nrow(design)>ncol(design),
              min(table(design[,"treated"])) >= 2)
    for (assay in c("atac","rna")) {
        path <- file.path(folder, paste0(assay,".csv"))
        if (!file.exists(path)) next
        counts <- read_matrix(path)
        stopifnot(identical(colnames(counts),rownames(design)))
        bins <- file.path(folder,"background.csv")
        if (assay == "atac" && file.exists(bins)) {
            bg <- read_matrix(bins)
            stopifnot(identical(colnames(bg), colnames(counts)), min(colSums(bg))>0)
            ref <- calcNormFactors(DGEList(bg), method="TMM")
            y <- DGEList(counts, lib.size=ref$samples$lib.size, norm.factors=ref$samples$norm.factors)
        } else {
            y <- calcNormFactors(DGEList(counts), method="TMM")
        }
        eff <- y$samples$lib.size * y$samples$norm.factors
        stopifnot(all(is.finite(eff)), min(eff)>0)
        write.csv(data.frame(donor=colnames(counts), effective_size=eff),
                  file.path(folder,paste0(assay,"_sizes.csv")), row.names=FALSE)
        y <- estimateDisp(y, design, robust=TRUE)
        fit <- glmQLFit(y, design, robust=TRUE)
        test <- glmQLFTest(fit, coef="treated")$table
        result <- data.frame(feature_id=rownames(test),log2FoldChange=test$logFC,
                             pvalue=test$PValue,padj=p.adjust(test$PValue,"BH"))
        if (assay == "atac") {
            v <- voom(y, design, plot=FALSE)
            alt <- eBayes(lmFit(v, design), robust=TRUE)
            result$voom_log2FoldChange <- alt$coefficients[,"treated"]
            result$voom_pvalue <- alt$p.value[,"treated"]
            result$voom_padj <- p.adjust(result$voom_pvalue,"BH")
        }
        stopifnot(all(is.finite(as.matrix(result[,-1]))))
        write.csv(result,file.path(folder,paste0(assay,"_edger.csv")),row.names=FALSE)
    }
}
if (file.exists(file.path(tmp,"pca.csv"))) {
    suppressPackageStartupMessages(library(Seurat))
    stopifnot(packageVersion("Seurat") == "5.2.1")
    pca <- read_matrix(file.path(tmp,"pca.csv"))
    lsi <- read_matrix("lsi.csv")
    stopifnot(identical(rownames(pca),rownames(lsi)))
    assay <- function(key) {
        x <- as(Matrix::readMM(file.path(tmp,paste0(key,".mtx"))),"CsparseMatrix")
        dimnames(x) <- list(paste0(key,seq_len(nrow(x))),rownames(pca))
        x
    }
    obj <- CreateSeuratObject(assay("rna"))
    obj[["ATAC"]] <- CreateAssayObject(counts=assay("atac"))
    obj[["pca"]] <- CreateDimReducObject(embeddings=pca,key="PC_",assay="RNA")
    obj[["lsi"]] <- CreateDimReducObject(embeddings=lsi,key="LSI_",assay="ATAC")
    obj <- FindMultiModalNeighbors(obj, reduction.list=list("pca","lsi"),
              dims.list=list(seq_len(ncol(pca)),seq_len(ncol(lsi))),
              k.nn=min(20L,floor(nrow(pca)/3)),knn.range=min(200L,nrow(pca)-1L),
              modality.weight.name=c("RNA.weight","ATAC.weight"),verbose=FALSE)
    w <- obj[[]][,c("RNA.weight","ATAC.weight")]
    stopifnot(identical(rownames(w),rownames(pca)),length(obj[["wsnn"]]@x)>0)
    write.csv(data.frame(cell_id=rownames(w),w),"wnn_weights.csv",row.names=FALSE)
    Matrix::writeMM(obj[["wsnn"]],"wnn_graph.mtx")
}
writeLines(capture.output(sessionInfo()),"R_session.txt")
