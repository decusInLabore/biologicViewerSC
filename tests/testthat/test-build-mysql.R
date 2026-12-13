## Runs only when a MySQL/MariaDB test database is configured:
##   BVSC_TEST_MYSQL_HOST, BVSC_TEST_MYSQL_PORT, BVSC_TEST_MYSQL_DB,
##   BVSC_TEST_MYSQL_USER, BVSC_TEST_MYSQL_PWD
test_that("MySQL build uploads exact values and creates a read-only user", {
    host <- Sys.getenv("BVSC_TEST_MYSQL_HOST")
    skip_if(host == "", "no MySQL test database configured")
    dir <- tempfile("bvsc"); dir.create(dir)
    op <- options(biologicViewerSC.verbose = FALSE); on.exit(options(op), add = TRUE)
    pid <- paste0("bvsctest_", format(Sys.time(), "%H%M%S"))
    r <- buildViewerApp(small_object_10x(), project_id = pid, projectPath = dir, dataMode = "MySQL",
                        host = host, port = as.integer(Sys.getenv("BVSC_TEST_MYSQL_PORT", "3306")),
                        dbname = Sys.getenv("BVSC_TEST_MYSQL_DB"), db.user = Sys.getenv("BVSC_TEST_MYSQL_USER"),
                        db.pwd = Sys.getenv("BVSC_TEST_MYSQL_PWD"), appDomains = "%")
    key <- utils::read.delim(file.path(r$appDir, "data/connect/db.txt"), stringsAsFactors = FALSE)
    con <- DBI::dbConnect(RMySQL::MySQL(), host = host, port = as.integer(key$port), dbname = key$db,
                          user = key$id, password = key$id2)
    on.exit(DBI::dbDisconnect(con), add = TRUE)
    expr <- DBI::dbGetQuery(con, paste0("SELECT gene, cellID, lg10Expr FROM ", r$tables$exprTb, " ORDER BY row_names"))
    expect_equal(expr, createDfExpr(small_object_10x()), ignore_attr = TRUE)
    expect_error(DBI::dbExecute(con, paste0("DROP TABLE ", r$tables$exprTb)))   # app user is read-only
    ## clean up with the admin account
    adm <- DBI::dbConnect(RMySQL::MySQL(), host = host, port = as.integer(key$port), dbname = key$db,
                          user = Sys.getenv("BVSC_TEST_MYSQL_USER"), password = Sys.getenv("BVSC_TEST_MYSQL_PWD"))
    for (tb in unlist(r$tables)) DBI::dbExecute(adm, paste0("DROP TABLE IF EXISTS ", tb))
    DBI::dbExecute(adm, paste0("DROP USER IF EXISTS '", key$id, "'@'%'"))
    DBI::dbDisconnect(adm)
})
