###############################################################################
## Database access for the viewer app                                        ##
##                                                                           ##
## One connection per R process is opened on first use and re-used by all    ##
## queries and sessions; it is re-opened if it was dropped (for example a    ##
## MySQL wait_timeout) and closed when the app stops.                        ##
## Must stay compatible with R >= 3.6 (the Crick external shiny server runs  ##
## R 3.6.0 with golem 0.2.1, shiny 1.7.1, DBI 1.1.0, RSQLite 2.2.0).        ##
###############################################################################

.dbCache <- new.env(parent = emptyenv())

#' Folder of the running app (the shiny working directory at start-up)
#' @noRd
appRoot <- function() {
    if (is.null(.dbCache$root)) .dbCache$root <- normalizePath(getwd())
    .dbCache$root
}

#' Path of the SQLite file of the app
#'
#' Relative paths in `data/connect/db.txt` are resolved against the app
#' folder. Apps made with older package versions sometimes stored a broken
#' path; then the standard location `data/appDataDb.sqlite` is used.
#' @noRd
resolveSqlitePath <- function(db) {
    cand <- c(if (nzchar(db) && grepl("^(/|[A-Za-z]:)", db)) db,
              if (nzchar(db)) file.path(appRoot(), db),
              file.path(appRoot(), "data", "appDataDb.sqlite"))
    hit <- cand[file.exists(cand)]
    if (length(hit) == 0) {
        stop("SQLite database not found. Looked for: ", paste(unique(cand), collapse = ", "), call. = FALSE)
    }
    hit[1]
}

#' Open (or re-use) the database connection of the app
#'
#' @param keyList Connection details from `assembleKeyList()`.
#' @return A DBI connection.
#' @noRd
getDbCon <- function(keyList) {
    con <- .dbCache$con
    if (!is.null(con) && DBI::dbIsValid(con)) return(con)
    if (keyList[["dataMode"]] == "SQLite") {
        con <- DBI::dbConnect(RSQLite::SQLite(), dbname = resolveSqlitePath(keyList[["dbname"]]),
                              flags = RSQLite::SQLITE_RO)
    } else {
        con <- DBI::dbConnect(RMySQL::MySQL(), user = keyList[["user"]], password = keyList[["DBpd"]],
                              host = keyList[["host"]], port = as.integer(keyList[["port"]]),
                              dbname = keyList[["dbname"]])
    }
    .dbCache$con <- con
    if (is.null(.dbCache$finalizer)) {
        reg.finalizer(.dbCache, function(e) closeDbCon(), onexit = TRUE)
        .dbCache$finalizer <- TRUE
    }
    con
}

#' Close the cached connection
#' @noRd
closeDbCon <- function() {
    if (!is.null(.dbCache$con)) try(DBI::dbDisconnect(.dbCache$con), silent = TRUE)
    .dbCache$con <- NULL
    invisible(NULL)
}

#' Run a read query; re-connects once if the connection was dropped
#' @noRd
dbQuery <- function(keyList, sql) {
    res <- tryCatch(DBI::dbGetQuery(getDbCon(keyList), sql), error = function(e) e)
    if (inherits(res, "error")) {
        closeDbCon()
        res <- DBI::dbGetQuery(getDbCon(keyList), sql)
    }
    res
}

#' Quote a table name (only letters, digits, underscores allowed)
#' @noRd
sqlTable <- function(x) {
    if (!grepl("^[A-Za-z0-9_]+$", x)) stop("Invalid table name: ", x, call. = FALSE)
    x
}

#' Cell ID normalisation used by apps built with biologicViewerSC < 0.2
#'
#' Old builders stored mangled cell IDs (`-` -> `.`, leading `X`), and the app
#' mapped them back with this function. New builds store the IDs unchanged.
#' @noRd
legacyCellId <- function(x) {
    x <- gsub("[.]", "-", x)
    x <- gsub("-", "_", x)
    gsub("^X", "", x)
}

#' Load the coordinate / meta data table once
#' @noRd
loadCoordinateTable <- function(keyList) {
    df <- dbQuery(keyList, paste0("SELECT * FROM ", sqlTable(keyList[["coordinateTbName"]])))
    df$row_names <- NULL
    df[["all"]] <- "all"
    df
}

#' Query the expression values of one gene
#'
#' @param keyList Connection details.
#' @param gene Gene name; must be one of the genes of the app.
#' @param idMode `"exact"` (new builds) or `"legacy"` (old builds).
#' @return Data frame with columns `gene`, `cellID`, `lg10Expr`.
#' @noRd
queryGene <- function(keyList, gene, idMode = "exact") {
    con <- getDbCon(keyList)
    sql <- paste0("SELECT * FROM ", sqlTable(keyList[["exprTbName"]]), " WHERE gene = ",
                  DBI::dbQuoteString(con, gene))
    df <- dbQuery(keyList, sql)
    names(df)[names(df) == "condition"] <- "cellID"
    names(df)[names(df) == "expr"] <- "lg10Expr"
    df$row_names <- NULL
    if (idMode == "legacy") df$cellID <- legacyCellId(df$cellID)
    df
}
