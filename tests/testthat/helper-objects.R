## Small test objects built from SeuratObject::pbmc_small (80 cells, 230 genes)
small_object <- function() {
    obj <- SeuratObject::pbmc_small
    obj <- suppressWarnings(SeuratObject::UpdateSeuratObject(obj))
    obj$sampleName <- ifelse(seq_len(ncol(obj)) <= 40, "WT", "KO")
    obj$clusterName <- paste0("C", as.character(obj$RNA_snn_res.1))
    obj
}
## the same object with an Assay5 (Seurat v5) RNA assay
small_object_v5 <- function() {
    obj <- small_object()
    suppressWarnings(obj[["RNA"]] <- methods::as(obj[["RNA"]], "Assay5"))
    obj
}
## cell names in 10x style (barcode-1)
small_object_10x <- function() {
    obj <- small_object()
    SeuratObject::RenameCells(obj, new.names = paste0(gsub("[^A-Z]", "", colnames(obj)), "-1"))
}
