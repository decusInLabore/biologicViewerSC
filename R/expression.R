###############################################################################
## Expression export                                                         ##
##                                                                           ##
## Works for Seurat v3/v4 objects (class "Assay") and Seurat v5 objects      ##
## (class "Assay5", including split layers). The matrix is never densified.  ##
###############################################################################

#' Get the normalised expression matrix of a Seurat object
#'
#' Returns the log-normalised expression matrix (genes x cells) as a sparse
#' `dgCMatrix`. Works for Seurat v3/v4 assays (`Assay`, slot `data`) and for
#' Seurat v5 assays (`Assay5`, layer `data`). Split v5 layers
#' (`data.1`, `data.2`, ...) are joined first.
#'
#' @param obj A Seurat object.
#' @param assay Assay to use. Default `"RNA"`.
#' @param layer Layer (v5) or slot (v3/v4) to use. Default `"data"`.
#'
#' @return A sparse `dgCMatrix` with genes as rows and cells as columns. Column
#'   names are the cell names of the object, unchanged.
#' @export
#' @examples
#' \dontrun{
#' m <- getExpressionMatrix(SeuratObject::pbmc_small)
#' dim(m)
#' }
getExpressionMatrix <- function(obj, assay = "RNA", layer = "data") {
    stopifnot(inherits(obj, "Seurat"))
    if (!assay %in% names(obj@assays)) {
        stop("Assay '", assay, "' not found. Available assays: ",
             paste(names(obj@assays), collapse = ", "), call. = FALSE)
    }
    a <- obj[[assay]]
    if (inherits(a, "Assay5")) {
        lyr <- SeuratObject::Layers(a, search = layer)
        if (length(lyr) == 0) {
            stop("Assay '", assay, "' has no '", layer, "' layer. Run Seurat::NormalizeData() first.",
                 call. = FALSE)
        }
        if (length(lyr) > 1) {
            bvscMessage("Joining ", length(lyr), " split '", layer, "' layers of assay '", assay, "'.")
            a <- SeuratObject::JoinLayers(a, layers = layer)
        }
        m <- SeuratObject::LayerData(a, layer = layer)
    } else {
        m <- methods::slot(a, layer)
    }
    if (length(m) == 0 || nrow(m) == 0) {
        stop("The '", layer, "' data of assay '", assay, "' is empty. Run Seurat::NormalizeData() first.",
             call. = FALSE)
    }
    if (!inherits(m, "dgCMatrix")) m <- methods::as(methods::as(m, "CsparseMatrix"), "generalMatrix")
    ## make sure the cell order matches the meta data
    m <- m[, colnames(obj), drop = FALSE]
    m
}

#' Create the long expression table of a Seurat object
#'
#' Converts the normalised expression matrix into a long table with one row
#' per non-zero (gene, cell) value. This is the table that the viewer queries
#' gene by gene. Only non-zero entries of the sparse matrix are touched, so
#' memory use scales with the number of non-zero values and not with
#' genes x cells.
#'
#' @param obj A Seurat object (v3, v4 or v5).
#' @param assay Assay to use. Default `"RNA"`.
#' @param geneSel Optional character vector of genes to export. `NULL` (default)
#'   exports all genes.
#' @param digits Number of decimals kept for the expression values. Default 3.
#' @param layer Layer/slot to export. Default `"data"`.
#'
#' @return A `data.frame` with columns `gene`, `cellID` and `lg10Expr`, sorted
#'   by gene. Cell IDs are the unchanged Seurat cell names.
#' @export
#' @examples
#' \dontrun{
#' dfExpr <- createDfExpr(SeuratObject::pbmc_small)
#' head(dfExpr)
#' }
createDfExpr <- function(obj, assay = "RNA", geneSel = NULL, digits = 3, layer = "data") {
    m <- getExpressionMatrix(obj, assay = assay, layer = layer)
    if (!is.null(geneSel)) {
        geneSel <- intersect(geneSel, rownames(m))
        if (length(geneSel) == 0) stop("None of the genes in geneSel are in the object.", call. = FALSE)
        m <- m[geneSel, , drop = FALSE]
    }
    ## transpose so that the column-major triplets come out sorted by gene
    tm <- Matrix::t(m)
    gene_idx <- rep.int(seq_len(ncol(tm)), diff(tm@p))
    keep <- tm@x > 0                   # drop explicitly stored zeros (and negative values)
    data.frame(
        gene = colnames(tm)[gene_idx[keep]],
        cellID = rownames(tm)[tm@i[keep] + 1L],
        lg10Expr = round(tm@x[keep], digits),
        stringsAsFactors = FALSE
    )
}

#' Pick a default gene for the viewer
#'
#' Selects the gene that is detected (value > 0) in the largest number of cells.
#' Computed on the sparse matrix, without densifying it.
#'
#' @param obj A Seurat object.
#' @param assay Assay to use. Default `"RNA"`.
#' @param exclude Regular expression of genes not to choose (default:
#'   mitochondrial and ribosomal genes, `"^(MT-|mt-|RP[SL]|Rp[sl])"`).
#' @param m Optional pre-computed expression matrix (from [getExpressionMatrix()]).
#'
#' @return A single gene name.
#' @export
selectDefaultGene <- function(obj = NULL, assay = "RNA", exclude = "^(MT-|mt-|RP[SL]|Rp[sl])", m = NULL) {
    if (is.null(m)) m <- getExpressionMatrix(obj, assay = assay)
    n <- diff(Matrix::t(m)@p)          # number of non-zero cells per gene
    names(n) <- rownames(m)
    keep <- !grepl(exclude, names(n))
    if (any(keep)) n <- n[keep]
    names(n)[which.max(n)]
}
