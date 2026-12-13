# Launch the ShinyApp (Do not remove this comment)
# Created by the biologicViewerSC package. Run locally with shiny::runApp("<this folder>")
# or copy the whole folder to a shiny server.

pkgload::load_all(export_all = FALSE, helpers = FALSE, attach_testthat = FALSE, quiet = TRUE)
options("golem.app.prod" = TRUE)
biologicViewerSCApp::run_app() # add parameters here (if any)
