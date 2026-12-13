###############################################################################
## AnnData (.h5ad) input                                                     ##
###############################################################################

#' Create a Seurat object from an AnnData export folder
#'
#' Reads the folder written by the python script
#' `export_anndata_for_viewer.py` (shipped with this package, see
#' `system.file("scripts", "export_anndata_for_viewer.py", package = "biologicViewerSC")`)
#' and returns a Seurat (v5) object ready for [scanObjParams()] and
#' [buildViewerApp()]: counts, log-normalised data, the cell meta data and
#' one dimensional reduction per exported embedding (`UMAP_1`, `UMAP_2`, ...).
#'
#' @param dir Export folder.
#' @param normalize If `TRUE` (default) the counts are log-normalised with
#'   `Seurat::NormalizeData()` (scale factor 10,000). Ignored if the export was
#'   made with `--x-is-normalised`; then the values are used as they are.
#' @param cleanLabels If `TRUE`, text labels in the meta data are cleaned for
#'   menus and database tables: spaces become `_`, `+` becomes `pos`, `-`
#'   becomes `neg`, other special characters become `_`. Colour columns
#'   (ending in `Color`/`_color`) and `cellID` are left unchanged. Default `FALSE`.
#' @param sampleNameColumn,clusterNameColumn If the meta data have no
#'   `sampleName` / `clusterName` column, they are copied from these columns
#'   when given.
#'
#' @return A Seurat object.
#' @seealso The vignette section "Starting from an AnnData (.h5ad) object".
#' @export
#' @examples
#' \dontrun{
#' ## in a shell:
#' ## python export_anndata_for_viewer.py data.h5ad viewer_export --counts-layer counts
#' OsC <- seuratFromAnndataExport("viewer_export", sampleNameColumn = "sample",
#'                                clusterNameColumn = "leiden")
#' params <- scanObjParams(OsC)
#' seuratObjectToLocalViewer(params = params, project_id = "myData", projectPath = "./", OsC = OsC)
#' }
seuratFromAnndataExport <- function(dir, normalize = TRUE, cleanLabels = FALSE,
                                    sampleNameColumn = NULL, clusterNameColumn = NULL) {
    f <- function(x) file.path(dir, x)
    need <- c("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz", "obs.csv.gz")
    miss <- need[!file.exists(f(need))]
    if (length(miss)) stop("Not an AnnData export folder; missing: ", paste(miss, collapse = ", "), call. = FALSE)
    info <- if (file.exists(f("export_info.json"))) {
        txt <- paste(readLines(f("export_info.json"), warn = FALSE), collapse = "")
        list(x_is_normalised = grepl('"x_is_normalised": *true', txt))
    } else list(x_is_normalised = FALSE)

    m <- methods::as(Matrix::readMM(f("matrix.mtx.gz")), "CsparseMatrix")
    genes <- utils::read.delim(f("features.tsv.gz"), header = FALSE, stringsAsFactors = FALSE)[[1]]
    cells <- utils::read.delim(f("barcodes.tsv.gz"), header = FALSE, stringsAsFactors = FALSE)[[1]]
    if (!identical(dim(m), c(length(genes), length(cells)))) stop("Matrix and gene/cell lists do not match.", call. = FALSE)
    dimnames(m) <- list(make.unique(genes), cells)

    md <- utils::read.csv(f("obs.csv.gz"), row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
    md <- md[cells, , drop = FALSE]
    if (cleanLabels) {
        keep <- grepl("(Color$|_color$|^cellID$)", names(md))
        clean <- function(x) {
            x <- gsub(" ", "_", x); x <- gsub("\\+", "pos", x); x <- gsub("-", "neg", x)
            x <- gsub("[^A-Za-z0-9_]", "_", x); x <- gsub("_+", "_", x); gsub("^_|_$", "", x)
        }
        for (n in names(md)[!keep]) if (is.character(md[[n]])) md[[n]] <- clean(md[[n]])
    }
    if (!"sampleName" %in% names(md) && !is.null(sampleNameColumn)) md$sampleName <- as.character(md[[sampleNameColumn]])
    if (!"clusterName" %in% names(md) && !is.null(clusterNameColumn)) md$clusterName <- as.character(md[[clusterNameColumn]])

    if (info$x_is_normalised) {
        obj <- SeuratObject::CreateSeuratObject(counts = m, meta.data = md)
        obj <- SeuratObject::SetAssayData(obj, layer = "data", new.data = m)
    } else {
        obj <- SeuratObject::CreateSeuratObject(counts = m, meta.data = md)
        if (normalize) obj <- Seurat::NormalizeData(obj, normalization.method = "LogNormalize",
                                                    scale.factor = 10000, verbose = FALSE)
    }
    for (ef in list.files(dir, pattern = "^embedding_.*\\.csv\\.gz$", full.names = TRUE)) {
        name <- sub("^embedding_(.*)\\.csv\\.gz$", "\\1", basename(ef))
        e <- as.matrix(utils::read.csv(ef, row.names = 1, check.names = FALSE))[cells, , drop = FALSE]
        colnames(e) <- paste0(name, "_", seq_len(ncol(e)))
        obj[[tolower(name)]] <- SeuratObject::CreateDimReducObject(embeddings = e, key = paste0(name, "_"),
                                                                    assay = "RNA")
    }
    if (length(obj@reductions) == 0) warning("No embeddings found in ", dir, call. = FALSE)
    obj
}
