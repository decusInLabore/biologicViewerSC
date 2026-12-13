## Loads a built app (as the shiny server does) and runs the feature view
## module server with shiny::testServer.
test_that("the built app starts, queries genes and builds plots", {
    skip_if_not_installed("pkgload")
    dir <- tempfile("bvsc"); dir.create(dir)
    op <- options(biologicViewerSC.verbose = FALSE); on.exit(options(op), add = TRUE)
    buildViewerApp(small_object_10x(), project_id = "apptest", projectPath = dir, dataMode = "SQLite",
                   geneDefault = "CD3E")
    app <- file.path(dir, "apptest_app")
    old <- setwd(app); on.exit(setwd(old), add = TRUE)
    pkgload::load_all(app, export_all = FALSE, helpers = FALSE, attach_testthat = FALSE, quiet = TRUE)
    on.exit(pkgload::unload("biologicViewerSCApp"), add = TRUE)
    ns <- asNamespace("biologicViewerSCApp")
    s <- ns$loadStartUpData()
    expect_identical(s$idMode, "exact")
    ## no UMAP in pbmc_small: the app opens on the first embedding (tSNE)
    expect_identical(unname(s$utilityList$dropDownList$x_axis$default), "TSNE_1")
    expect_identical(unname(s$utilityList$dropDownList$y_axis$default), "TSNE_2")
    expect_identical(s$utilityList$allGenes[1], "CD3E")
    expect_false(anyDuplicated(s$utilityList$allGenes) > 0)
    e <- ns$createDfExprSel(s, "CD3E")
    expect_true(all(e$cellID %in% s$dfCoord$cellID))       # 10x IDs join without rewriting
    ## SQL injection attempt falls back to the default gene
    bad <- ns$createDfExprSel(s, "x' OR '1'='1")
    expect_identical(unique(bad$gene), "CD3E")
    ## run_app() passes the start-up list via golem options; mock that here
    local_mocked_bindings(get_golem_options = function(which = NULL) if (identical(which, "startUpList")) s else list(startUpList = s),
                          .package = "golem")
    shiny::testServer(ns$mod_scFeatureView_server, args = list(id = "fv"), {
        session$setInputs(gene = "CD3E", x_axis = "TSNE_1", y_axis = "TSNE_2", splitByColumn = "sampleName",
                          colorBy = "clusterName", dotsize = 1, lowColor = "#D3D3D3", dotcolor = "darkblue",
                          background = "white", showPlotLegend = TRUE)
        p <- rPlots()
        expect_length(p, 2)                                    # WT and KO panels
        expect_s3_class(p[[1]], "ggplot")
        invisible(ggplot2::ggplot_build(p[[1]]))
        session$setInputs(colorBy = "lg10Expr")
        invisible(ggplot2::ggplot_build(rPlots()[[2]]))
    })
})
