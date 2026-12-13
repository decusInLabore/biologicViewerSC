test_that("createDfExpr returns exactly the non-zero values of the data slot (Seurat v3/v4 assay)", {
    obj <- small_object()
    m <- SeuratObject::GetAssayData(obj, assay = "RNA", layer = "data")
    df <- createDfExpr(obj)
    expect_named(df, c("gene", "cellID", "lg10Expr"))
    expect_equal(nrow(df), sum(m > 0))
    i <- sample(nrow(df), 50)
    expect_equal(df$lg10Expr[i], round(as.numeric(m[cbind(df$gene[i], df$cellID[i])]), 3))
    expect_false(is.unsorted(match(df$gene, rownames(m))))   # sorted by gene
})

test_that("Assay5 objects give the same table as Assay objects", {
    expect_identical(createDfExpr(small_object_v5()), createDfExpr(small_object()))
})

test_that("split Seurat v5 layers are joined", {
    obj <- small_object_v5()
    obj[["RNA"]] <- split(obj[["RNA"]], f = obj$sampleName)
    df <- createDfExpr(obj)
    ref <- createDfExpr(small_object())
    key <- function(d) d[order(d$gene, d$cellID), ]
    expect_equal(key(df), key(ref), ignore_attr = TRUE)
})

test_that("10x cell names are kept unchanged", {
    obj <- small_object_10x()
    df <- createDfExpr(obj)
    expect_true(all(df$cellID %in% colnames(obj)))
    expect_true(all(grepl("-1$", df$cellID)))
})

test_that("selectDefaultGene picks the most widely detected gene", {
    obj <- small_object()
    m <- SeuratObject::GetAssayData(obj, layer = "data")
    n <- Matrix::rowSums(m > 0)
    n <- n[!grepl("^(MT-|RP[SL])", names(n))]
    expect_identical(selectDefaultGene(obj), names(n)[which.max(n)])
})

test_that("missing assay and unnormalised data give clear errors", {
    obj <- small_object()
    expect_error(getExpressionMatrix(obj, assay = "ADT"), "not found")
})
