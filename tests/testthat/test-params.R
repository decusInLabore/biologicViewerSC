test_that("scanObjParams returns the expected menu structure", {
    p <- scanObjParams(small_object())
    expect_named(p, c("x_axis", "y_axis", "splitPlotsBy", "colorPlotsBy", "catColorList"))
    expect_identical(unname(p$x_axis[1]), "lg10Expr")
    expect_true("sampleName" %in% p$splitPlotsBy)
    expect_identical(names(p$splitPlotsBy)[p$splitPlotsBy == "all"], "None")
    expect_false("cellID" %in% p$colorPlotsBy)
})

test_that("column names containing 'all' are not relabelled", {
    obj <- small_object()
    obj$small_cells <- rep(c("a", "b"), 40)
    p <- scanObjParams(obj)
    expect_true("small_cells" %in% p$splitPlotsBy)
    expect_identical(names(p$splitPlotsBy)[p$splitPlotsBy == "small_cells"], "Small_cells")
})

test_that("tSNE axes come before PCs (tSNE list no longer overwritten)", {
    p <- scanObjParams(small_object())
    ax <- unname(p$x_axis)
    expect_lt(match("TSNE_1", ax), match("PC_1", ax))
})

test_that("existing colour columns win, other categories use the Crick palette", {
    obj <- small_object()
    obj$sampleColor <- ifelse(obj$sampleName == "WT", "#123456", "#654321")
    p <- scanObjParams(obj)
    expect_identical(p$catColorList$sampleName[c("WT", "KO")], c(WT = "#123456", KO = "#654321"))
    n <- length(p$catColorList$clusterName)
    expect_identical(unname(p$catColorList$clusterName), crickGroupPalette(n))
})

test_that("samples are shaded within their sample group", {
    obj <- small_object()
    obj$sampleName <- rep(c("WT_1", "WT_2", "KO_1", "KO_2"), each = 20)
    obj$sample_group <- sub("_[0-9]$", "", obj$sampleName)
    p <- scanObjParams(obj)
    expect_identical(unname(p$catColorList$sampleName[c("WT_1", "WT_2")]), crickSampleShades("#3264B9", 2))
})

test_that("Seurat 5 lower-case umap keys become UMAP_1/UMAP_2", {
    obj <- small_object()
    emb <- SeuratObject::Embeddings(obj, "tsne"); colnames(emb) <- c("umap_1", "umap_2")
    obj[["umap"]] <- SeuratObject::CreateDimReducObject(embeddings = emb, key = "umap_", assay = "RNA")
    expect_true(all(c("UMAP_1", "UMAP_2") %in% names(createDfCoord(obj))))
    expect_true("UMAP_1" %in% scanObjParams(obj)$x_axis)
})
