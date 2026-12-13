## Writes a folder in the format of inst/scripts/export_anndata_for_viewer.py
## and reads it back with seuratFromAnndataExport().
write_export <- function(obj, dir) {
    dir.create(dir, showWarnings = FALSE)
    m <- SeuratObject::GetAssayData(obj, layer = "counts")
    tmp <- tempfile(fileext = ".mtx"); Matrix::writeMM(m, tmp)
    con <- gzfile(file.path(dir, "matrix.mtx.gz"), "w"); writeLines(readLines(tmp), con); close(con)
    utils::write.table(rownames(m), gzfile(file.path(dir, "features.tsv.gz")), row.names = FALSE, col.names = FALSE, quote = FALSE)
    utils::write.table(colnames(m), gzfile(file.path(dir, "barcodes.tsv.gz")), row.names = FALSE, col.names = FALSE, quote = FALSE)
    md <- obj@meta.data[, c("orig.ident", "sampleName", "RNA_snn_res.1")]
    md$label <- ifelse(seq_len(nrow(md)) %% 2 == 0, "CD4+ T", "B-cell")
    utils::write.csv(md, gzfile(file.path(dir, "obs.csv.gz")))
    e <- SeuratObject::Embeddings(obj, "tsne"); colnames(e) <- c("UMAP_1", "UMAP_2")
    utils::write.csv(e, gzfile(file.path(dir, "embedding_UMAP.csv.gz")))
    writeLines('{"x_is_normalised": false}', file.path(dir, "export_info.json"))
}

test_that("seuratFromAnndataExport rebuilds counts, normalised data, meta data and embeddings", {
    obj <- small_object()
    dir <- tempfile("adexport")
    write_export(obj, dir)
    o2 <- seuratFromAnndataExport(dir, clusterNameColumn = "RNA_snn_res.1", cleanLabels = TRUE)
    expect_identical(colnames(o2), colnames(obj))
    expect_equal(as.matrix(SeuratObject::LayerData(o2, layer = "counts")),
                 as.matrix(SeuratObject::GetAssayData(obj, layer = "counts")), ignore_attr = TRUE)
    ref <- Seurat::NormalizeData(obj, verbose = FALSE)
    expect_equal(as.matrix(SeuratObject::LayerData(o2, layer = "data")),
                 as.matrix(SeuratObject::GetAssayData(ref, layer = "data")), ignore_attr = TRUE)
    expect_true(all(c("UMAP_1", "UMAP_2") %in% names(createDfCoord(o2))))
    expect_setequal(unique(o2$label), c("CD4pos_T", "Bnegcell"))
    expect_true("clusterName" %in% names(o2@meta.data))
})

test_that("a folder that is not an export gives a clear error", {
    expect_error(seuratFromAnndataExport(tempdir()), "Not an AnnData export folder")
})
