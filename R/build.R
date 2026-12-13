###############################################################################
## Build a viewer app from a Seurat object                                   ##
###############################################################################

#' Build a single-cell viewer app from a Seurat object
#'
#' Creates the shiny app folder `<projectPath>/<project_id>_app` and fills
#' the viewer database. With `dataMode = "SQLite"`, all data go into the file
#' `<project_id>_app/data/appDataDb.sqlite` and the app folder is
#' self-contained. With `dataMode = "MySQL"`, the tables are uploaded to a
#' MySQL/MariaDB database and a read-only database user is created for the
#' app.
#'
#' Steps: (1) check the object and add `cellID`, `clusterName` and
#' `sampleName` if needed, (2) choose the default gene, (3) write the
#' expression, gene and cell tables, (4) write the menu and colour parameter
#' files, (5) copy the app template and write `data/connect/db.txt`.
#'
#' The object can come from Seurat v3, v4 or v5 (assay classes `Assay` and
#' `Assay5`). The assay must be normalised (`NormalizeData()`); the `data`
#' slot/layer is exported. Split v5 layers are joined automatically.
#'
#' @param OsC A Seurat object. It needs at least one dimensional reduction
#'   (UMAP recommended) and the meta data columns `sampleName` and
#'   `clusterName`. If they are missing, `sampleName` is taken from
#'   `orig.ident` and `clusterName` from `seurat_clusters`.
#' @param project_id Project id: letters, digits and underscores. The app
#'   folder is `<project_id>_app`; database tables are
#'   `<project_id>_PCA`, `<project_id>_gene_expr_tb` and `<project_id>_geneID_tb`.
#' @param projectPath Folder in which the app folder is created.
#' @param params Parameter list from [scanObjParams()]. Created if `NULL`.
#' @param dataMode `"SQLite"` (local file database) or `"MySQL"`
#'   (MySQL/MariaDB server).
#' @param geneDefault Gene shown when the app opens. Default: the gene
#'   detected in most cells (see [selectDefaultGene()]).
#' @param assay Assay to export. Default `"RNA"`.
#' @param defaultSplitOption Meta data column used to split the plots when the
#'   app opens (for example `"sampleName"`).
#' @param overwrite If the app folder exists: `FALSE` (default) stops,
#'   `TRUE` moves the old folder to `<project_id>_app_bak_<time>` (it is never
#'   deleted) and builds a new one.
#' @param host,port,dbname MySQL only: server, port and database (schema).
#' @param db.user,db.pwd MySQL only: user and password of an account that can
#'   create tables and users and grant privileges on `dbname`. The password
#'   is not written anywhere.
#' @param appDomains MySQL only: host patterns from which the app user may
#'   connect (for example the shiny server name and `"10.%"`).
#' @param dfExpr Optional pre-computed expression table from [createDfExpr()].
#'
#' @return Invisibly, a list with the app folder (`appDir`), the default gene,
#'   the table names and the time spent in each step (`timings`, seconds).
#' @export
#' @examples
#' \dontrun{
#' params <- scanObjParams(OsC)
#' buildViewerApp(OsC, project_id = "pbmc", projectPath = "./", params = params,
#'                dataMode = "SQLite")
#' shiny::runApp("pbmc_app")
#' }
buildViewerApp <- function(OsC, project_id, projectPath = "./", params = NULL,
                           dataMode = c("SQLite", "MySQL"), geneDefault = NULL, assay = "RNA",
                           defaultSplitOption = NULL, overwrite = FALSE,
                           host = NULL, port = 6008, dbname = NULL, db.user = NULL, db.pwd = NULL,
                           appDomains = c("bioinformatics.crick.ac.uk", "10.%"),
                           dfExpr = NULL) {
    dataMode <- match.arg(dataMode)
    t_all <- proc.time()[["elapsed"]]
    timings <- c()
    step <- function(label, expr) {
        t0 <- proc.time()[["elapsed"]]
        bvscMessage("* ", label)
        res <- force(expr)
        timings[[label]] <<- round(proc.time()[["elapsed"]] - t0, 2)
        invisible(res)
    }

    ## ---- checks ---------------------------------------------------------------
    if (!inherits(OsC, "Seurat")) stop("OsC must be a Seurat object.", call. = FALSE)
    checkSqlIdentifier(project_id, "project_id")
    if (nchar(project_id) > 40) stop("project_id must have at most 40 characters.", call. = FALSE)
    if (dataMode == "MySQL") {
        for (a in c("host", "dbname", "db.user", "db.pwd")) {
            if (is.null(get(a)) || identical(get(a), "")) stop("dataMode = 'MySQL' needs '", a, "'.", call. = FALSE)
        }
        checkSqlIdentifier(dbname, "database name")
    }
    if (length(OsC@reductions) == 0) {
        stop("The object has no dimensional reduction. Run RunPCA()/RunUMAP() first.", call. = FALSE)
    }
    projectPath <- normalizePath(projectPath, mustWork = TRUE)
    appDir <- file.path(projectPath, paste0(project_id, "_app"))
    if (dir.exists(appDir)) {
        if (!overwrite) {
            stop("App folder ", appDir, " exists. Use overwrite = TRUE to move it to a backup and rebuild.",
                 call. = FALSE)
        }
        bak <- paste0(appDir, "_bak_", format(Sys.time(), "%Y%m%d_%H%M%S"))
        if (!file.rename(appDir, bak)) stop("Could not move ", appDir, " to ", bak, call. = FALSE)
        bvscMessage("Existing app folder moved to ", bak)
    }

    ## ---- meta data ------------------------------------------------------------
    md <- OsC@meta.data
    if (!"clusterName" %in% names(md)) {
        if ("seurat_clusters" %in% names(md)) {
            OsC$clusterName <- paste0("C", as.character(md$seurat_clusters))
            bvscMessage("No 'clusterName' column: created from 'seurat_clusters'.")
        } else {
            OsC$clusterName <- "C1"
            bvscMessage("No 'clusterName' or 'seurat_clusters' column: all cells set to 'C1'.")
        }
    }
    if (!"sampleName" %in% names(md)) {
        OsC$sampleName <- if ("orig.ident" %in% names(md)) as.character(md$orig.ident) else "Sample1"
        bvscMessage("No 'sampleName' column: created from 'orig.ident'.")
    }

    tb <- list(coordTb = paste0(project_id, "_PCA"),
               exprTb = paste0(project_id, "_gene_expr_tb"),
               geneTb = paste0(project_id, "_geneID_tb"))

    ## ---- expression -----------------------------------------------------------
    m <- step("expression matrix", getExpressionMatrix(OsC, assay = assay))
    allGenes <- rownames(m)
    if (!is.null(geneDefault) && !geneDefault %in% allGenes) {
        bvscMessage("geneDefault '", geneDefault, "' not in the object; choosing a default gene.")
        geneDefault <- NULL
    }
    if (is.null(geneDefault)) geneDefault <- step("default gene", selectDefaultGene(m = m))
    bvscMessage("  default gene: ", geneDefault)
    if (is.null(dfExpr)) {
        dfExpr <- step("expression table", createDfExpr(OsC, assay = assay))
    } else {
        names(dfExpr)[names(dfExpr) == "condition"] <- "cellID"
        dfExpr <- dfExpr[, c("gene", "cellID", "lg10Expr")]
    }
    rm(m)
    bvscMessage("  ", format(nrow(dfExpr), big.mark = ","), " non-zero values, ",
                format(length(unique(dfExpr$gene)), big.mark = ","), " genes, ", ncol(OsC), " cells")
    dfGene <- data.frame(gene = unique(dfExpr$gene), stringsAsFactors = FALSE)
    dfGene$gene_id <- seq_len(nrow(dfGene))

    ## ---- cell table -----------------------------------------------------------
    dfCoord <- step("cell table", createDfCoord(OsC))
    for (n in names(dfCoord)) if (is.character(dfCoord[[n]])) dfCoord[[n]][is.na(dfCoord[[n]])] <- "NA"

    ## ---- database -------------------------------------------------------------
    sqliteFile <- file.path(appDir, "data", "appDataDb.sqlite")
    con <- openBuildConnection(dataMode, sqliteFile = sqliteFile, host = host, port = port,
                               user = db.user, password = db.pwd, dbname = dbname)
    on.exit(try(DBI::dbDisconnect(con), silent = TRUE), add = TRUE)
    step("write gene table", writeViewerTable(con, tb$geneTb, dfGene, dataMode, index = "gene",
                                              mysqlTypes = c(gene = "VARCHAR(100) NULL")))
    step("write expression table", writeViewerTable(
        con, tb$exprTb, dfExpr, dataMode, index = "gene", autoIncrementId = TRUE,
        mysqlTypes = c(gene = "VARCHAR(100) NULL", cellID = "VARCHAR(100) NULL",
                       lg10Expr = "DECIMAL(6,3) NULL")))
    rm(dfExpr)
    step("write cell table", writeViewerTable(con, tb$coordTb, dfCoord, dataMode, index = "cellID"))
    if (dataMode == "SQLite") DBI::dbExecute(con, "ANALYZE")

    ## ---- parameters -----------------------------------------------------------
    if (is.null(params)) params <- step("scan parameters", scanObjParams(OsC))
    chrCols <- names(dfCoord)[vapply(dfCoord, is.character, TRUE)]
    params$splitPlotsBy <- params$splitPlotsBy[params$splitPlotsBy %in% c("all", chrCols)]
    if (!is.null(defaultSplitOption)) {
        if (defaultSplitOption %in% params$splitPlotsBy) {
            first <- params$splitPlotsBy == defaultSplitOption
            params$splitPlotsBy <- c(params$splitPlotsBy[first], params$splitPlotsBy[!first])
        } else {
            bvscMessage("defaultSplitOption '", defaultSplitOption, "' is not a split option; ignored.")
        }
    }
    params$colorPlotsBy <- params$colorPlotsBy[params$colorPlotsBy %in% c("lg10Expr", "all", names(dfCoord))]
    for (ax in c("x_axis", "y_axis")) params[[ax]] <- params[[ax]][params[[ax]] %in% c("lg10Expr", names(dfCoord))]

    ## ---- app folder -----------------------------------------------------------
    step("copy app template", {
        tmpl <- system.file("scAppTemplate", package = "biologicViewerSC")
        if (tmpl == "") stop("App template not found in the biologicViewerSC installation.", call. = FALSE)
        dir.create(appDir, recursive = TRUE, showWarnings = FALSE)
        ok <- file.copy(list.files(tmpl, full.names = TRUE), appDir, recursive = TRUE)
        if (!all(ok)) stop("Copying the app template failed.", call. = FALSE)
    })
    writeAppParameterFiles(project_id = project_id, projectPath = projectPath, params = params)

    ## ---- connection file ------------------------------------------------------
    connectDir <- file.path(appDir, "data", "connect")
    dir.create(connectDir, recursive = TRUE, showWarnings = FALSE)
    if (dataMode == "SQLite") {
        dfID <- data.frame(type = "main", dataMode = "SQLite", url = "", port = "", id = "", id2 = "",
                           db = "data/appDataDb.sqlite", coordTb = tb$coordTb, exprTb = tb$exprTb,
                           geneTb = tb$geneTb, default = geneDefault)
    } else {
        appUser <- substr(paste0(project_id, "_app"), 1, 32)
        appPwd <- randomPassword(20)
        step("create read-only app user", createAppDbUser(con, appUser, appPwd, dbname, unlist(tb), appDomains))
        dfID <- data.frame(type = "main", dataMode = "MySQL", url = host, port = port, id = appUser,
                           id2 = appPwd, db = dbname, coordTb = tb$coordTb, exprTb = tb$exprTb,
                           geneTb = tb$geneTb, default = geneDefault)
        rm(appPwd)
    }
    fn <- file.path(connectDir, "db.txt")
    utils::write.table(dfID, fn, row.names = FALSE, sep = "\t")
    if (dataMode == "MySQL") Sys.chmod(fn, mode = "0640", use_umask = FALSE)

    timings[["total"]] <- round(proc.time()[["elapsed"]] - t_all, 2)
    bvscMessage("App created in ", appDir, " (", timings[["total"]], " s).")
    bvscMessage("Run it with: shiny::runApp('", appDir, "')")
    invisible(list(appDir = appDir, dataMode = dataMode, geneDefault = geneDefault,
                   tables = tb, sqliteFile = if (dataMode == "SQLite") sqliteFile else NULL,
                   timings = timings))
}

#' Create a viewer app with a local SQLite database
#'
#' Wrapper around [buildViewerApp()] with `dataMode = "SQLite"`. The app
#' folder contains all data (`data/appDataDb.sqlite`) and can be copied as a
#' whole to a shiny server.
#'
#' @inheritParams buildViewerApp
#' @param dataMode Kept for backward compatibility; must be `"SQLite"`.
#' @param ... Further arguments passed to [buildViewerApp()] (for example
#'   `defaultSplitOption`, `overwrite`, `assay`).
#' @return See [buildViewerApp()].
#' @export
#' @examples
#' \dontrun{
#' seuratObjectToLocalViewer(params = scanObjParams(OsC), project_id = "pbmc",
#'                           projectPath = "./", OsC = OsC, geneDefault = "CD3E")
#' }
seuratObjectToLocalViewer <- function(params = NULL, project_id = "testApp", projectPath = "./", OsC = NULL,
                                      dataMode = "SQLite", geneDefault = NULL, dfExpr = NULL, ...) {
    if (!identical(dataMode, "SQLite")) stop("seuratObjectToLocalViewer() only supports dataMode = 'SQLite'. Use seuratObjectToViewer() for MySQL.", call. = FALSE)
    buildViewerApp(OsC = OsC, project_id = project_id, projectPath = projectPath, params = params,
                   dataMode = "SQLite", geneDefault = geneDefault, dfExpr = dfExpr, ...)
}

#' Create a viewer app with a MySQL/MariaDB database
#'
#' Wrapper around [buildViewerApp()] with `dataMode = "MySQL"` (or
#' `"SQLite"`). The tables are uploaded with the account `db.user`, and a
#' read-only user for the app is created. Its name and password are written to
#' `data/connect/db.txt` in the app folder.
#'
#' @inheritParams buildViewerApp
#' @param seuratAssayToUse Assay to export (same as `assay` in
#'   [buildViewerApp()]).
#' @param clusterNameColumn,sampleNameColumn Meta data columns to use as
#'   `clusterName` / `sampleName` if those columns do not exist.
#' @param ... Further arguments passed to [buildViewerApp()].
#' @return See [buildViewerApp()].
#' @export
#' @examples
#' \dontrun{
#' seuratObjectToViewer(params = scanObjParams(OsC), project_id = "pbmc", projectPath = "./",
#'                      OsC = OsC, dataMode = "MySQL", host = "db.server.org", port = 3306,
#'                      dbname = "sc_data", db.user = "admin", db.pwd = pwd)
#' }
seuratObjectToViewer <- function(params = NULL, project_id = "testApp", projectPath = "./", OsC = NULL,
                                 dataMode = "MySQL", host = NULL, port = 6008, dbname = NULL,
                                 db.pwd = NULL, db.user = NULL,
                                 appDomains = c("bioinformatics.crick.ac.uk", "10.%"),
                                 geneDefault = NULL, dfExpr = NULL, clusterNameColumn = "clusterName",
                                 sampleNameColumn = "sampleName", seuratAssayToUse = "RNA",
                                 defaultSplitOption = NULL, ...) {
    md <- OsC@meta.data
    if (!"clusterName" %in% names(md) && clusterNameColumn %in% names(md)) OsC$clusterName <- as.character(md[[clusterNameColumn]])
    if (!"sampleName" %in% names(md) && sampleNameColumn %in% names(md)) OsC$sampleName <- as.character(md[[sampleNameColumn]])
    buildViewerApp(OsC = OsC, project_id = project_id, projectPath = projectPath, params = params,
                   dataMode = dataMode, geneDefault = geneDefault, assay = seuratAssayToUse,
                   defaultSplitOption = defaultSplitOption, host = host, port = port, dbname = dbname,
                   db.user = db.user, db.pwd = db.pwd, appDomains = appDomains, dfExpr = dfExpr, ...)
}
