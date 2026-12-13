#' biologicViewerSC: interactive shiny viewers for single-cell RNA-seq data
#'
#' Build a shiny viewer app from a Seurat object in two steps:
#' [scanObjParams()] creates the display parameters (menus and colours), and
#' [buildViewerApp()] (or the wrappers [seuratObjectToLocalViewer()] for a
#' local SQLite database and [seuratObjectToViewer()] for MySQL/MariaDB)
#' writes the data and the app folder.
#'
#' @keywords internal
#' @importFrom Matrix t
"_PACKAGE"

## The generated app (inst/scAppTemplate) runs on these packages. They are
## imported so that installing biologicViewerSC also installs everything a
## local app needs.
#' @noRd
.appRuntimePackages <- function() {
    list(shiny::runApp, golem::get_golem_options, pkgload::load_all, config::get,
         DT::datatable, colourpicker::colourInput, markdown::markdownToHTML, htmltools::tags)
}

## column names used inside ggplot2::aes() in plot_prep_report()
utils::globalVariables(c("Dcolor", "..density..", "x_axis", "y_axis"))
