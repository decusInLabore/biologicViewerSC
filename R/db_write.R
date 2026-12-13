###############################################################################
## Fast table writing for the viewer database (SQLite file or MySQL/MariaDB) ##
###############################################################################

#' Open a database connection for building a viewer
#' @noRd
openBuildConnection <- function(dataMode, sqliteFile = NULL, host = NULL, port = 6008,
                                user = NULL, password = NULL, dbname = NULL) {
    if (dataMode == "SQLite") {
        dir.create(dirname(sqliteFile), recursive = TRUE, showWarnings = FALSE)
        con <- DBI::dbConnect(RSQLite::SQLite(), dbname = sqliteFile)
        DBI::dbGetQuery(con, "PRAGMA journal_mode = OFF")
        DBI::dbExecute(con, "PRAGMA synchronous = OFF")
        DBI::dbExecute(con, "PRAGMA cache_size = -500000")   # ~500 MB page cache while writing
        DBI::dbExecute(con, "PRAGMA temp_store = MEMORY")
        con
    } else {
        DBI::dbConnect(RMySQL::MySQL(), host = host, port = as.integer(port), user = user,
                       password = password, dbname = dbname,
                       client.flag = RMySQL::CLIENT_LOCAL_FILES)
    }
}

#' MySQL column types for a data frame
#' @noRd
mysqlColumnTypes <- function(df, overrides = NULL) {
    types <- vapply(names(df), function(n) {
        x <- df[[n]]
        if (is.logical(x)) return("TINYINT NULL")
        if (is.integer(x)) return(if (all(is.na(x)) || max(abs(x), na.rm = TRUE) < 2e9) "INT NULL" else "BIGINT NULL")
        if (is.numeric(x)) return("DOUBLE NULL")
        w <- suppressWarnings(max(nchar(as.character(x), type = "bytes"), na.rm = TRUE))
        if (!is.finite(w)) w <- 10
        if (w <= 250) sprintf("VARCHAR(%d) NULL", max(10L, as.integer(ceiling(w * 1.2))))
        else "TEXT NULL"
    }, "")
    if (!is.null(overrides)) types[names(overrides)] <- overrides
    types
}

#' Write a table into the viewer database, replacing an existing table
#'
#' SQLite: a single `dbWriteTable()` inside one transaction. MySQL/MariaDB: the
#' table is created with explicit column types and filled with one
#' `LOAD DATA LOCAL INFILE` from a temporary tab-separated file. Indices are
#' created after loading.
#'
#' @param con DBI connection from `openBuildConnection()`.
#' @param name Table name.
#' @param df Data frame to write.
#' @param dataMode `"SQLite"` or `"MySQL"`.
#' @param index Columns to index (one index per column).
#' @param mysqlTypes Optional named character vector of MySQL column types.
#' @param autoIncrementId MySQL only: add an auto-increment primary key
#'   `row_names` (layout of tables written by earlier versions).
#' @noRd
writeViewerTable <- function(con, name, df, dataMode, index = NULL, mysqlTypes = NULL,
                             autoIncrementId = FALSE) {
    checkSqlIdentifier(name, "table name")
    q <- function(x) DBI::dbQuoteIdentifier(con, x)
    if (dataMode == "SQLite") {
        DBI::dbWithTransaction(con, {
            DBI::dbExecute(con, paste("DROP TABLE IF EXISTS", q(name)))
            DBI::dbWriteTable(con, name, df)
        })
    } else {
        types <- mysqlColumnTypes(df, mysqlTypes)
        cols <- paste(q(names(df)), types, collapse = ",\n  ")
        if (autoIncrementId) cols <- paste0(cols, ",\n  `row_names` INT NOT NULL AUTO_INCREMENT PRIMARY KEY")
        DBI::dbExecute(con, paste("DROP TABLE IF EXISTS", q(name)))
        DBI::dbExecute(con, sprintf("CREATE TABLE %s (\n  %s\n) ENGINE=InnoDB DEFAULT CHARSET=utf8mb4", q(name), cols))
        tmp <- tempfile(fileext = ".tsv")
        on.exit(unlink(tmp), add = TRUE)
        data.table::fwrite(df, tmp, sep = "\t", quote = "auto", na = "NULL", col.names = TRUE,
                           logical01 = TRUE, scipen = 50L)
        DBI::dbExecute(con, sprintf(
            "LOAD DATA LOCAL INFILE '%s' INTO TABLE %s CHARACTER SET utf8mb4 FIELDS TERMINATED BY '\\t' OPTIONALLY ENCLOSED BY '\"' ESCAPED BY '' LINES TERMINATED BY '\\n' IGNORE 1 LINES (%s)",
            tmp, q(name), paste(q(names(df)), collapse = ", ")))
        n <- DBI::dbGetQuery(con, paste("SELECT COUNT(*) AS n FROM", q(name)))$n
        if (as.numeric(n) != nrow(df)) {
            stop("MySQL upload of table ", name, " incomplete: ", n, " of ", nrow(df), " rows.", call. = FALSE)
        }
    }
    for (col in index) {
        idx <- substr(paste0("idx_", name, "_", col), 1, 64)
        DBI::dbExecute(con, sprintf("CREATE INDEX %s ON %s (%s)", q(idx), q(name), q(col)))
    }
    invisible(nrow(df))
}

#' Create (or re-create) the read-only database user of a viewer app
#'
#' Drops and re-creates the user for every allowed host pattern, and grants
#' SELECT on the app's tables only.
#' @noRd
createAppDbUser <- function(con, appUser, password, dbname, tables, domains) {
    checkSqlIdentifier(dbname, "database name")
    if (!grepl("^[A-Za-z0-9_]{1,32}$", appUser)) stop("Invalid app user name '", appUser, "'.", call. = FALSE)
    for (d in domains) {
        if (!grepl("^[A-Za-z0-9_.%-]+$", d)) stop("Invalid host pattern '", d, "'.", call. = FALSE)
        acct <- sprintf("'%s'@'%s'", appUser, d)
        DBI::dbExecute(con, paste("DROP USER IF EXISTS", acct))
        DBI::dbExecute(con, paste("CREATE USER", acct, "IDENTIFIED BY", DBI::dbQuoteString(con, password)))
        for (tb in tables) {
            DBI::dbExecute(con, sprintf("GRANT SELECT ON `%s`.`%s` TO %s", dbname, checkSqlIdentifier(tb, "table name"), acct))
        }
    }
    invisible(TRUE)
}
