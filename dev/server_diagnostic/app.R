## Diagnostic app (biologicViewerSC optimisation, 2026-12): runs the viewer data + plot code paths on this server
## Usage: copy this file into a NEW folder next to the viewer apps on the shiny server (e.g. <users>/myapps_diag_app/app.R),
## edit the app names in runAll(), and open the URL. It reports R/package versions and runs start-up, queries and plots.
library(shiny)
here <- getwd()
testApp <- function(app) {
  target <- normalizePath(file.path(here, "..", app), mustWork = FALSE); step <- "start"
  out <- tryCatch({
    setwd(target); on.exit(setwd(here))
    step <- "load_all"; pkgload::load_all(".", export_all = FALSE, helpers = FALSE, attach_testthat = FALSE, quiet = TRUE)
    ns <- asNamespace("biologicViewerSCApp")
    step <- "loadStartUpData"; t0 <- Sys.time(); s <- ns$loadStartUpData(); t_start <- as.numeric(Sys.time() - t0, units = "secs")
    shiny::shinyOptions(golem_options = list(startUpList = s))
    msg <- c()
    for (cb in c("lg10Expr", "clusterName")) {
      step <- paste("createDfTemp", cb); t0 <- Sys.time()
      d <- ns$createDfTemp(startUpList = s, gene = "ISG15", splitByColumn = "sampleName", colorBy = cb, x_axis = "UMAP_1", y_axis = "UMAP_2")
      ct <- ns$createColorTable(startUpList = s, colorBy = cb); cols <- if (cb == "lg10Expr") NULL else stats::setNames(as.vector(ct$dotColor), as.vector(ct[, cb]))
      step <- paste("featureViewPlot", cb)
      for (i in seq_along(d$plot_data_names)) {
        p <- ns$featureViewPlot(df = d$plot_data[[i]], plot_name = d$plot_data_names[i], colorBy = cb, dotsize = 1, lowColor = "#D3D3D3",
               dotcolor = "darkblue", background = "white", x_axis = "UMAP_1", y_axis = "UMAP_2", maxX = d$dimVec[2], minX = d$dimVec[1],
               maxY = d$dimVec[4], minY = d$dimVec[3], geneSel = "ISG15", maxExpr = d$maxExpr, showPlotLegend = TRUE, colVec = cols)
        invisible(ggplot2::ggplot_build(p))
      }
      msg <- c(msg, sprintf("%s: %d panels (%s), %d cells expressing, %.2f s", cb, length(d$plot_data_names), paste(d$plot_data_names, collapse = "/"),
                            sum(sapply(d$plot_data, function(z) sum(z$lg10Expr > 0))), as.numeric(Sys.time() - t0, units = "secs")))
    }
    pkgload::unload("biologicViewerSCApp")
    c(sprintf("OK %s: startup %.2f s, genes %d, idMode %s, dataMode %s", app, t_start, length(s$utilityList$allGenes), s$idMode, s$keyList$dataMode), paste("  ", msg))
  }, error = function(e) { try(pkgload::unload("biologicViewerSCApp"), silent = TRUE); paste0("ERROR ", app, " at '", step, "': ", conditionMessage(e)) })
  out
}
runAll <- function() {
  tryCatch(c(unlist(lapply(c("PBMC_sqlite_optim_app", "PBMC_mysql_optim_app"), testApp)), "", R.version.string),
           error = function(e) paste("TOP-LEVEL ERROR:", conditionMessage(e)))
}
ui <- function(req) fluidPage(tags$h4("biologicViewerSC server diagnostic"), tags$pre(paste(runAll(), collapse = "\n")))
shinyApp(ui, function(input, output, session) {})
