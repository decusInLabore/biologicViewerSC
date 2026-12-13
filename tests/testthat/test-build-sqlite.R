build_small <- function(dir, obj = small_object(), ...) {
    withr_opts <- options(biologicViewerSC.verbose = FALSE); on.exit(options(withr_opts))
    args <- utils::modifyList(list(OsC = obj, project_id = "test", projectPath = dir, dataMode = "SQLite"), list(...))
    do.call(buildViewerApp, args)
}

test_that("SQLite build creates a complete, self-contained app", {
    dir <- tempfile("bvsc"); dir.create(dir)
    r <- build_small(dir, geneDefault = "CD3E")
    app <- file.path(dir, "test_app")
    expect_true(all(file.exists(file.path(app, c("app.R", "DESCRIPTION", "R/fct_db.R",
        "data/appDataDb.sqlite", "data/connect/db.txt", "parameters/menuParameters.txt",
        "parameters/colorParameters.txt")))))
    key <- utils::read.delim(file.path(app, "data/connect/db.txt"), stringsAsFactors = FALSE)
    expect_identical(key$db, "data/appDataDb.sqlite")      # relative, whatever projectPath is
    expect_identical(key$default, "CD3E")
    con <- DBI::dbConnect(RSQLite::SQLite(), file.path(app, "data/appDataDb.sqlite"))
    on.exit(DBI::dbDisconnect(con))
    tabs <- DBI::dbListTables(con)
    expect_setequal(tabs[!grepl("^sqlite_", tabs)], c("test_PCA", "test_gene_expr_tb", "test_geneID_tb"))
    expr <- DBI::dbGetQuery(con, "SELECT gene, cellID, lg10Expr FROM test_gene_expr_tb")
    expect_equal(expr, createDfExpr(small_object()), ignore_attr = TRUE)
    coord <- DBI::dbGetQuery(con, "SELECT * FROM test_PCA")
    expect_setequal(coord$cellID, colnames(small_object()))
})

test_that("an existing app folder is never overwritten silently", {
    dir <- tempfile("bvsc"); dir.create(dir)
    build_small(dir)
    expect_error(build_small(dir), "exists")
    build_small(dir, overwrite = TRUE)
    expect_length(list.files(dir, pattern = "^test_app_bak_"), 1)
})

test_that("invalid project ids are rejected", {
    dir <- tempfile("bvsc"); dir.create(dir)
    expect_error(build_small(dir, project_id = "bad id;"), "project_id")
})

test_that("MySQL build needs connection details", {
    expect_error(buildViewerApp(small_object(), "x", tempdir(), dataMode = "MySQL"), "needs")
})
