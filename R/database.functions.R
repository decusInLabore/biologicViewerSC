###############################################################################
# (19) upload.datatable.to.database()
###############################################################################

## Indexing of gene name column
# CREATE INDEX idx_mgi_symbol ON p268_rna_seq_table(mgi_symbol)

# 2021-08-1 Added sqlite options #

#' Upload a data frame to a SQLite or MySQL/MariaDB table (legacy)
#'
#' Writes `df.data` in chunks of `increment` rows into `dbTableName`, sets the
#' MySQL column types given in `db.col.parameter.list` and creates indices.
#' Kept for scripts written for earlier versions; the viewer builder now uses
#' a faster single-transaction / `LOAD DATA` writer (see [buildViewerApp()]).
#'
#' @param host,port,user,password MySQL/MariaDB connection (ignored for SQLite).
#' @param prim.data.db Database name (MySQL) or SQLite file path.
#' @param dbTableName Table name.
#' @param df.data Data frame to upload.
#' @param db.col.parameter.list Named list: names are MySQL column type
#'   definitions, values are regular expressions of the columns that get that
#'   type (see [inferDBcategories()]).
#' @param increment Rows per chunk.
#' @param new.table If `TRUE`, an existing table is replaced.
#' @param first.row.name.index Start value of the `row_names` column.
#' @param startOnlyWithConnectionCount1 Wait until no other connections of the
#'   user are open (MySQL only).
#' @param cols2Index Columns to index.
#' @param indexName Optional index names.
#' @param mode `"MySQL"` or `"SQLite"`.
#' @param addRowNamesColumn Add a `row_names` column.
#'
#' @return Called for its side effect (the table is written); returns `NULL`
#'   invisibly.
#' @seealso [buildViewerApp()], [inferDBcategories()]
#' @export
upload.datatable.to.database <- function(
    host = NULL,
    port = 6008,
    user = NULL,
    password = NULL,
    prim.data.db = "project.database",
    dbTableName = "rnaseqdbTableName",
    df.data = "df.data.to.upload",
    db.col.parameter.list = list(
        "VARCHAR(255) CHARACTER SET latin1 COLLATE latin1_swedish_ci" = c("gene_description"),
        "VARCHAR(50) CHARACTER SET latin1 COLLATE latin1_swedish_ci" = c("ENSG", "ENSMUSG", "hgnc_symbol", "mgi_symbol", "uniprot", "entrezgene","display_ptm", "^sequence_window", "p_site_env","for_GSEA_gene_chip","associated_gene_name", "gene_type"),
        "VARCHAR(1) CHARACTER SET latin1 COLLATE latin1_swedish_ci" = c("ppos", "amino_acid", "charge","known_site"),
        "BIGINT(8) NULL DEFAULT NULL" = c("row_names"),
        "INT(8) NULL DEFAULT NULL" = c("row_id", "cluster_order","cluster_id", "count_cut_off", "^position$", "raw_counts"),
        "DECIMAL(6,3) NULL DEFAULT NULL" = c("norm_counts", "NES", "logFC", "lg2_avg", "intensity", "^int", "iBAQ","^localization_prob$"),
        "DECIMAL(6,5) NULL DEFAULT NULL" = c("padj", "pvalue","^pep$")
    ),
    increment = 5000,
    new.table = FALSE,
    first.row.name.index = 1,
    startOnlyWithConnectionCount1 = FALSE,
    cols2Index = NULL,
    indexName = NULL,
    mode = "MySQL",
    addRowNamesColumn = TRUE
){
    
    if (sum( nchar(names(df.data)) > 64) > 0){
        print("Table names clipped to 64 characters.")
        names(df.data) <- substr(names(df.data), 1, 64)
    }
    
    
    if (startOnlyWithConnectionCount1){
        
        ## helper function ##
        getConnectonCount <- function(
            user= "user",
            password = "password",
            dbname = "prim.data.db",
            host = "host",
            port = 6008){
            
            if (mode == "SQLite"){
                
                dbDB <- DBI::dbConnect(
                    drv = RSQLite::SQLite()
                )
                
            } else {
                
                dbDB <- DBI::dbConnect(
                    drv = RMySQL::MySQL(),
                    user = user,
                    password = password,
                    host = host,
                    port = port
                    
                )
                
            }
            
            
            
            connectionCount <- as.numeric(
                DBI::dbGetQuery(
                    dbDB,
                    "SELECT COUNT(1) ConnectionCount, user FROM information_schema.processlist WHERE user <> 'system user' AND user = 'boeingS' GROUP BY user;"
                )$ConnectionCount
            )
            
            DBI::dbDisconnect(dbDB)
            
            return(connectionCount)
        }
        
        connectionCount <- getConnectonCount(
            user= user,
            password = password,
            dbname = prim.data.db,
            host = host,
            port = port
        )
        
        while (connectionCount > 2){
            print(paste(connectionCount, "connections open. Sleep 30 seconds and try again."))
            
            Sys.sleep(30)
            
            
            connectionCount <- getConnectonCount(
                user= user,
                password = password,
                dbname = prim.data.db,
                host = host,
                port = port
            )
            
            
        }
        
    }
    
    ## Uploading of data frame to database. Happens only if all columns are defined ##
    # library(RMySQL)
    ## Connect to MySQL to check existence of database ##
    if (mode == "SQLite"){
        
        # create path to database. To do that, split everything that's not the database file name. 
        pos <- grep("/", prim.data.db)
        if (length(pos) > 0){
            prim.data.dbPath <- unlist(strsplit(prim.data.db, "/"))[1:(length(unlist(strsplit(prim.data.db, "/")))-1)]
            prim.data.dbPath <- paste0(prim.data.dbPath, collapse = "/")    
        } else {
            prim.data.dbPath <- "./"
        }
        
        
        if (!dir.exists(prim.data.dbPath)){
            dir.create(prim.data.dbPath, recursive = T)
        }
        
        
        dbDB <- DBI::dbConnect(
            drv = RSQLite::SQLite(),
            dbname=paste0(prim.data.db)
        )
        
        
        
    } else {
        
        dbDB <- DBI::dbConnect(
            drv = RMySQL::MySQL(),
            user = user,
            password = password,
            host = host,
            port = port,
            #dbname=prim.data.db,
            new.table = TRUE
        )
        
        ## Create the database if it does not exist already##
        res <- DBI::dbGetQuery(
            dbDB,
            paste(
                "CREATE DATABASE IF NOT EXISTS ",
                prim.data.db,
                sep = ""
            )
        )
        
    }
    
    
    
    
    
    RMySQL::dbDisconnect(dbDB)
    
    ## Ensure that df.data has a row_names column ##
    if (addRowNamesColumn){
        df.data[["row_names"]] <- first.row.name.index:(first.row.name.index+nrow(df.data)-1)
    }
    
    ## Check if all columns are assigned in db.col.parameter.list ##
    all.col.string.vec <- as.vector(do.call('c', db.col.parameter.list))
    
    ## Create a vector that contains all col names that contain at least in part the string in all.cols.vec
    
    ###############################################################################
    ## Function start                                                            ##
    get.all.col.names.with.these.strings <- function(all.col.string.vec){
        all.assigned.cols <- vector(mode="character", length=0)
        for (i in 1:length(all.col.string.vec)){
            pos <- grep(all.col.string.vec[i], names(df.data))
            if (length(pos) > 0){
                all.assigned.cols <- append(all.assigned.cols, names(df.data)[pos])
            }
        }
        return(all.assigned.cols)
    }
    
    ## End of function                                                           ##
    ###############################################################################
    all.assigned.cols <- get.all.col.names.with.these.strings(all.col.string.vec)
    
    ## Ensure that all database columns are assigned ##
    not.assigned <- names(df.data)[!(names(df.data) %in% all.assigned.cols)]
    
    if (length(not.assigned) == 0){
        print("All database columns are defined. Uploading to database...")
    } else {
        print(
            paste0(
                "The following database columns have not been defined: ",
                paste(not.assigned,
                      collapse = ', '
                ),
                ". Datatable completed.")
        )
        stop(not.assigned)
    }
    
    
    
    ## Establish connection ##
    if (mode == "SQLite"){
        
        dbDB <- DBI::dbConnect(
            drv = RSQLite::SQLite(),
            dbname=paste0(prim.data.db)
        )
        
    } else {
        
        dbDB <- DBI::dbConnect(
            drv = RMySQL::MySQL(),
            user = user,
            password = password,
            host = host,
            port = port,
            dbname=prim.data.db
        )
        
    }
    
    
    
    ## Remove all tables with the same name from db ##
    if (new.table){
        res <- DBI::dbExecute(
            dbDB,
            paste(
                "DROP TABLE IF EXISTS ",
                dbTableName,
                sep = ""
            )
        )
        RMySQL::dbDisconnect(dbDB)
    }
    
    ## Upload up to increment rows in one go ##
    iter <- nrow(df.data)%/%increment
    if (nrow(df.data)%%increment != 0){
        iter <- iter + 1
    }
    
    totalRows <- nrow(df.data)
    
    ## Begin of loop
    #res <- purrr::map(1:iter, function(i){
    for (i in 1:iter){
        if (nrow(df.data) > increment){
            limit <- increment
        } else {
            limit <- nrow(df.data)
        }
        ## index ranges instead of shrinking df.data (that copied the whole table per chunk)
        rowStart <- (i - 1) * increment + 1
        rowEnd <- min(i * increment, totalRows)
        df.temp <- df.data[rowStart:rowEnd, , drop = FALSE]
        
        uploaded = FALSE
        attempt <- 0
        while (!uploaded){
            attempt <- attempt + 1
            if (attempt > 3) stop("Upload of rows ", rowStart, "-", rowEnd, " failed 3 times.", call. = FALSE)
            tryCatch({
                
                ## Establish connection ##
                if (mode == "SQLite"){
                    
                    dbDB <- DBI::dbConnect(
                        drv = RSQLite::SQLite(),
                        dbname=paste0(prim.data.db)
                    )
                    
                } else {
                    
                    dbDB <- DBI::dbConnect(
                        drv = RMySQL::MySQL(),
                        user = user,
                        password = password,
                        host = host,
                        port = port,
                        dbname=prim.data.db
                    )
                    
                }
                
                
                ## Upload new dataframe to database ##
                res <- DBI::dbWriteTable(
                    dbDB,
                    dbTableName,
                    df.temp,
                    row.names = FALSE,
                    append = TRUE,
                    overwrite = FALSE
                )
                
                RMySQL::dbDisconnect(dbDB)
                uploaded = TRUE
                #dbDisconnect(dbDB)
            }, error=function(e){cat("Upload error:", conditionMessage(e), "\n"); try(DBI::dbDisconnect(dbDB), silent = TRUE)})
        }
        
        bvscMessage(rowEnd, " rows out of ", totalRows, " processed...")
        ## Connect to database for dbtable upload  ##
    }  #End of upload loop
    
    print("Processing successfully completed")
    ####################################################
    ## Function alterDBtable
    alterDBtable <- function(
        cmd.string = "mysql command",
        user = "user",
        password = "password",
        dbname = "prim.data.db",
        host = "host",
        port = 6008
    ){
        ## Establish connection ##
        if (mode == "SQLite"){
            
            dbDB <- DBI::dbConnect(
                drv = RSQLite::SQLite(),
                dbname=paste0(prim.data.db)
            )
            
        } else {
            
            dbDB <- DBI::dbConnect(
                drv = RMySQL::MySQL(),
                user = user,
                password = password,
                host = host,
                port = port,
                dbname=prim.data.db
            )
            
        }
        
        
        tryCatch({
            DBI::dbExecute(
                dbDB,
                cmd.string
            )}, error=function(e) {paste0("Alter not executed. cmd.vector[", i, "]")})
        
        RMySQL::dbDisconnect(dbDB)
        
        
    }
    
    ## End of function ##
    ######################
    mysql.cmd = ""
    if (new.table){
        alterDBtable(
            cmd.string = paste(
                "ALTER TABLE `",
                dbTableName,
                "` ADD UNIQUE(`row_names`)",
                sep = ""
            ),
            user = user,
            password = password,
            dbname = prim.data.db,
            host = host,
            port = port
        )
        
        ## Describe key columns in database table ##
        mysql.cmd <- paste(
            "ALTER TABLE `",
            dbTableName,
            "` ADD UNIQUE(`row_names`)",
            sep = ""
        )
        
        
        alterDBtable(
            cmd.string = paste(
                "ALTER TABLE `",
                dbTableName,
                "` ADD PRIMARY KEY(`row_names`)",
                sep = ""
            ),
            user = user,
            password = password,
            dbname = prim.data.db,
            host = host,
            port = port
        )
        
        
        
        
        ###############################################################################
        ## Characterize and define secondary database columns                        ##
        for (i in 1:length(db.col.parameter.list)) {
            descriptor <- names(db.col.parameter.list[i])
            cols.in.class <-
                get.all.col.names.with.these.strings(db.col.parameter.list[[i]])
            
            if (length(cols.in.class) > 0) {
                print(
                    paste0(
                        "Assigned ",
                        paste0(cols.in.class, collapse = ', '),
                        " as ",
                        descriptor, "."
                    )
                )
                
                ## Assign column names to MySQL class ##
                alteration.string <-
                    paste0("ALTER TABLE ", dbTableName, " ")
                for (j in 1:length(cols.in.class)) {
                    alteration.string <- paste0(
                        alteration.string,
                        paste0(
                            "CHANGE `", cols.in.class[j], "` `", cols.in.class[j], "` ", descriptor, ", "
                        )
                    )
                }
                ## Remove last comma from string
                alteration.string <-
                    substr(alteration.string, 1, (nchar(alteration.string) - 2))
                
                ## Carry out alteration
                ## Connect to database for dbtable upload  ##
                ## Connection is repated to avoid loss of a short lived connection.
                alterDBtable(
                    cmd.string = alteration.string,
                    user = user,
                    password = password,
                    dbname = prim.data.db,
                    host = host,
                    port = port
                )
            }
            #print(alteration.string)
            mysql.cmd <- append(mysql.cmd,
                                alteration.string)
            
            #dbGetQuery(dbDB,
            #           alteration.string)
            
            
        }
        
    }
    ## End characterize and define secondary database columns                  ##
    #############################################################################
    ## Add index based on row namems ##
    
    if (length(cols2Index) > 0){
        for (i in 1:length(cols2Index)){
            print("...indexing...")
            
            
            ## Get all existing indixes
            if (mode == "SQLite"){
                
                dbDB <- DBI::dbConnect(
                    drv = RSQLite::SQLite(),
                    dbname=prim.data.db
                )
                
                ## get all existing indeces
                listCmd <- paste0(
                    "SELECT name FROM sqlite_master WHERE type = 'index';"
                )
                
                indexVec <- as.vector(DBI::dbGetQuery(
                    dbDB,
                    listCmd
                )[,1])
                
            }
            
            if (!is.null(indexName)){
                if (!is.na(indexName[i])){
                    indexCmdName <- indexName[i]
                } else {
                    indexCmdName <- paste0("idx_",cols2Index[i])
                }
            } else {
                indexCmdName <- paste0("idx_",cols2Index[i])
            }
            
            
            if (mode == "SQLite"){
                while (sum(indexCmdName %in% indexVec) > 0){
                    indexCmdName <- paste0(indexCmdName, sample(9, 1))
                }
            }
            
            cmd.string <- paste0("CREATE INDEX ",indexCmdName," ON ",dbTableName," (",cols2Index[i],")")
            
            
            ## Establish connection ##
            if (mode == "SQLite"){
                
                dbDB <- DBI::dbConnect(
                    drv = RSQLite::SQLite(),
                    dbname=prim.data.db
                )
                
                ## get all existing indeces
                listCmd <- paste0(
                    "SELECT name FROM sqlite_master WHERE type = 'index';"
                )
                
                indexVec <- DBI::dbGetQuery(
                    dbDB,
                    listCmd
                )
                
            } else {
                
                dbDB <- DBI::dbConnect(
                    drv = RMySQL::MySQL(),
                    user = user,
                    password = password,
                    host = host,
                    port = port,
                    dbname=prim.data.db
                )
                
            }
            
            
            
            tryCatch({
                DBI::dbExecute(
                    dbDB,
                    cmd.string
                )}, error=function(e) {stop(paste0("Database table not uploaded. Problem adding index ",cols2Index[i],"."))})
            
            DBI::dbDisconnect(dbDB)
            
            print(paste0("Datatable ", dbTableName, " successfully uploaded and column(s) ",paste(cols2Index, collapse = " ")," indexed."))
        }
    }
    return(mysql.cmd)
}



## End of function                                                           ##
###############################################################################

###############################################################################
## Function inferDBcategories                                                ##

#' Infer MySQL column types for a data frame
#'
#' Chooses a MySQL column type for every column of `dfData`: `INT`/`BIGINT` for
#' integers, `DECIMAL` (precision from the largest absolute value) or `DOUBLE`
#' for other numbers, and `VARCHAR(10..255)`/`TEXT` (from the longest value)
#' for text. The result is the `db.col.parameter.list` argument of
#' [upload.datatable.to.database()].
#'
#' @param dfData A data frame.
#' @return A named list: names are MySQL type definitions, values are
#'   regular expressions (`^column$`) of the columns with that type. A
#'   `row_names` column is always included as `BIGINT`.
#' @export
#' @examples
#' inferDBcategories(data.frame(gene = c("CD3E", "MS4A1"), lg10Expr = c(1.5, 2.25)))
inferDBcategories <- function(
    dfData
){
    dbCatList <- list()
    
    for (i in 1:ncol(dfData)){
        classLabel <- ""
        maxStringLength <- max(nchar(as.character(dfData[,i])), na.rm = T) + 2
        
        if (is.numeric(dfData[,i])){
            if (is.integer(dfData[,i])){
                if (maxStringLength <= 8) {
                    classLabel <- "INT(8) NULL DEFAULT NULL"
                } else {
                    classLabel <- "BIGINT(8) NULL DEFAULT NULL"
                }
            } else {
                absMax <- suppressWarnings(max(abs(dfData[,i]), na.rm = TRUE))
                if (!is.finite(absMax)) absMax <- 0
                if (absMax < 1){
                    classLabel <- "DECIMAL(6,5) NULL DEFAULT NULL"
                } else if (absMax < 1000){
                    classLabel <- "DECIMAL(6,3) NULL DEFAULT NULL"
                } else if (absMax < 10000){
                    classLabel <- "DECIMAL(6,1) NULL DEFAULT NULL"
                } else {
                    classLabel <- "DOUBLE NULL DEFAULT NULL"
                }
            }
        } else {
            ## Running as character
            classLabel <- "TEXT CHARACTER SET utf8 COLLATE utf8_general_ci"
            if (maxStringLength < 10){
                classLabel <- "VARCHAR(10) CHARACTER SET utf8 COLLATE utf8_general_ci"
            } else if (maxStringLength < 50){
                classLabel <- "VARCHAR(50) CHARACTER SET utf8 COLLATE utf8_general_ci"
            } else if (maxStringLength < 100){
                classLabel <- "VARCHAR(100) CHARACTER SET utf8 COLLATE utf8_general_ci"
            } else if (maxStringLength < 255){
                classLabel <- "VARCHAR(255) CHARACTER SET utf8 COLLATE utf8_general_ci"
            }
        }
        
        pos <- grep(classLabel, names(dbCatList), fixed=TRUE)
        if (length(pos) > 0 ){
            dbCatList[[classLabel]] <- c(dbCatList[[classLabel]], paste0("^", names(dfData)[i], "$"))
        } else {
            dbCatList[[classLabel]] <- paste0("^", names(dfData)[i], "$")
        }
        
    }
    
    
    
    ## Make sure row_names is prsent ##
    classLabel <- "BIGINT(8) NULL DEFAULT NULL"
    pos <- grep(classLabel, names(dbCatList), fixed=TRUE)
    if (length(pos) > 0){
        dbCatList[[classLabel]] <- c(dbCatList[[classLabel]], paste0("^row_names$"))
    } else {
        dbCatList[[classLabel]] <- paste0("^row_names$")
    }
    
    return(dbCatList)
}

## EOF inferDB category                                                      ##
###############################################################################

###############################################################################
## Create user and assign privileges                                         ##


# Maximum length for maria db username is 16 #

#' Create a read-only MySQL user for a viewer app (legacy)
#'
#' Creates (or re-creates) a MySQL/MariaDB user for every host pattern in
#' `domains`, grants it `SELECT` on the app's tables and writes the connection
#' file `db.txt` into `accessFilePath`. If `db.txt` already exists, its user
#' and password are re-used. New builds use [buildViewerApp()], which does
#' this automatically.
#'
#' @param accessFilePath Folder for `db.txt` (the app's `data/connect/`).
#' @param hostDbUrl,port Database server and port.
#' @param appUserName User name for the app (at most 15 characters are used).
#' @param geneDefault Default gene written to `db.txt`.
#' @param domains Host patterns from which the app may connect.
#' @param dbname Database (schema) name.
#' @param tables Named vector of the app's tables (`coordTb`, `exprTb`, `geneTb`).
#' @param recreateProjectUser Kept for backward compatibility.
#' @param dbAdminUser,dbAdminPwd Account with `CREATE USER` and `GRANT` rights.
#' @param dataMode Written to `db.txt`.
#'
#' @return Called for its side effects; returns `NULL` invisibly.
#' @seealso [buildViewerApp()]
#' @export
assignDbUsersAndPrivileges <- function(
    accessFilePath,
    hostDbUrl = "10.27.241.82",
    port = 6008,
    appUserName,
    geneDefault = NULL,
    domains = c("shiny-bioinformatics.crick.ac.uk", "10.%"),
    dbname = "prim.data.db",
    tables,
    recreateProjectUser = TRUE,
    dbAdminUser = "boeings",
    dbAdminPwd = "db.pwd",
    dataMode = "MySQL"
) {
    
    ## Maximum length for app user name is 16
    appUserName <- substr(appUserName, 1, 15)
    
    ############################
    ## Helper function
    doQuery <- function(
        user = "db.user",
        password = "db.upload.pwd",
        host = "host",
        port = 6008,
        dbname = "primDataDB",
        query = "mysql db query",
        #existingAccessFileName = existingAccessFileName
        resOut = FALSE,
        geneDefault = NULL
    ){
        dbDB <- DBI::dbConnect(
            drv = RMySQL::MySQL(),
            user = user,
            password = password,
            host = host,
            port = port,
            dbname = dbname
        )
        
        tryCatch(res <- DBI::dbGetQuery(dbDB, query), error = function(c) {
            c$message <- stop(paste0("Error in ", query, "."))
        })
        
        
        DBI::dbDisconnect(dbDB)
        if (resOut){
            return(res)
        }
        
    }
    
    
    if (file.exists(paste0(accessFilePath, "db.txt"))){
        df <- utils::read.delim(paste0(accessFilePath, "db.txt"), header = T, sep="\t", stringsAsFactors = F)
        sPwd <- as.vector(df$id2)
        sUser <- as.vector(df$id)
    } else {
        sUser <- substr(appUserName, 1, 30)
        sPwd <- randomPassword(20)
    }
    
    if (!file.exists(paste0(accessFilePath, "db.txt"))){
        ## Create user in db
        for (k in 1:length(domains)) {
            query0 <- paste0("SELECT User, Host FROM mysql.user WHERE User = '",sUser,"' AND Host = '",domains[k],"';")
            
            res <- doQuery(
                user = dbAdminUser,
                password = dbAdminPwd,
                host = hostDbUrl,
                port = port,
                dbname = dbname,
                query = query0,
                #existingAccessFileName = existingAccessFileName
                resOut = TRUE
            )
            
            if (nrow(res) > 0){
                query0a <- paste0("DROP USER '",sUser,"'@'",domains[k],"';")
                #doQuery(Obio, query = query0a)
                
                doQuery(
                    user = dbAdminUser,
                    password = dbAdminPwd,
                    host = hostDbUrl,
                    port = port,
                    dbname = dbname,
                    query = query0a,
                    #existingAccessFileName = existingAccessFileName
                    resOut = FALSE
                )
            }
            
            query1 <- paste0(
                "CREATE USER '",
                sUser,
                "'@'",domains[k],"' IDENTIFIED BY '",
                sPwd,
                "';"
            )
            
            doQuery(
                user = dbAdminUser,
                password = dbAdminPwd,
                host = hostDbUrl,
                port = port,
                dbname = dbname,
                query = query1,
                #existingAccessFileName = existingAccessFileName
                resOut = FALSE
            )
        } # End for k-loop user fix
        
        
        ## Make password file
        ## Create log-in file ##
        
        
        dfID <- data.frame(
            type = "main",
            dataMode = dataMode,
            url = hostDbUrl,
            port = port,
            id = sUser,
            id2 = sPwd,
            db = dbname,
            coordTb = tables["coordTb"],
            exprTb = tables["exprTb"],
            geneTb = tables["geneTb"],
            default = geneDefault
        )
        
        if (!file.exists(accessFilePath)){
            dir.create(accessFilePath, recursive = T)
        }
        
        utils::write.table(dfID, paste0(accessFilePath, "db.txt"), row.names = F, sep="\t")
        ## Done making password file
    }
    
    ## Done creating users for all domains                                   ##
    ###########################################################################
    
    ###########################################################################
    ## GRANT access to the app user to all relevant tables                   ##
    for (i in 1:length(tables)){
        for (k in 1:length(domains)){
            query7 <- paste0(
                "GRANT SELECT on ", dbname,".",tables[i], " TO '",sUser,"'@'",domains[k],"';"
            )
            
            doQuery(
                user = dbAdminUser,
                password = dbAdminPwd,
                host = hostDbUrl,
                port = port,
                dbname = dbname,
                query = query7,
                #existingAccessFileName = existingAccessFileName
                resOut = FALSE
            )
        }
    }
    ## Done                                                                  ##
    ###########################################################################
    
}
## End of function assignDbUsersAndPrivileges                                ##
###############################################################################

###############################################################################
## Kill connections                                                          ##

#' Close all open RMySQL connections of this R session
#'
#' Disconnects every connection of the RMySQL driver. Useful after an
#' interrupted upload left connections open. Note that this also closes
#' connections opened by other code in the same session.
#'
#' @return Invisibly, `NULL`.
#' @export
killDbConnections <- function () {
    all_cons <- DBI::dbListConnections(RMySQL::MySQL())
    print(all_cons)
    for(con in all_cons)
        res <- DBI::dbDisconnect(con)
    #print(paste(length(all_cons), " connections killed."))
}
##                                                                           ##
###############################################################################

###############################################################################
## Upload datatable infile                                                   ##

#' Upload an expression table to MySQL with LOAD DATA LOCAL INFILE (legacy)
#'
#' Writes `df.data` (columns `gene`, `cellID`, `lg10Expr`) to a temporary CSV
#' file and loads it into `dbTableName` with `LOAD DATA LOCAL INFILE`, then
#' indexes the `gene` column. The server must allow `local_infile`. New builds
#' use [buildViewerApp()].
#'
#' @param host,port,user,password MySQL/MariaDB connection.
#' @param prim.data.db Database (schema) name.
#' @param dbTableName Table name.
#' @param df.data Data frame with columns `gene`, `cellID`, `lg10Expr`.
#' @param db.col.parameter.list Kept for backward compatibility (the table
#'   layout is fixed).
#' @param new.table Kept for backward compatibility (the table is replaced).
#' @param cols2Index,indexName Kept for backward compatibility (`gene` is indexed).
#' @param mode Must be `"MySQL"`.
#' @param tempFileName Temporary CSV file.
#'
#' @return Called for its side effect; returns `NULL` invisibly.
#' @export
uploadDbTableInfile <- function(
    host = NULL,
    port = 6008,
    user = NULL,
    password = NULL,
    prim.data.db = "project.database",
    dbTableName = "rnaseqdbTableName",
    df.data = "df.data.to.upload",
    db.col.parameter.list = list(
        "VARCHAR(255) CHARACTER SET latin1 COLLATE latin1_swedish_ci" = c("gene_description"),
        "VARCHAR(50) CHARACTER SET latin1 COLLATE latin1_swedish_ci" = c("ENSG", "ENSMUSG", "hgnc_symbol", "mgi_symbol", "uniprot", "entrezgene","display_ptm", "^sequence_window", "p_site_env","for_GSEA_gene_chip","associated_gene_name", "gene_type"),
        "VARCHAR(1) CHARACTER SET latin1 COLLATE latin1_swedish_ci" = c("ppos", "amino_acid", "charge","known_site"),
        "BIGINT(8) NULL DEFAULT NULL" = c("row_names"),
        "INT(8) NULL DEFAULT NULL" = c("row_id", "cluster_order","cluster_id", "count_cut_off", "^position$", "raw_counts"),
        "DECIMAL(6,3) NULL DEFAULT NULL" = c("norm_counts", "NES", "logFC", "lg2_avg", "intensity", "^int", "iBAQ","^localization_prob$"),
        "DECIMAL(6,5) NULL DEFAULT NULL" = c("padj", "pvalue","^pep$")
    ),
    new.table = TRUE,
    cols2Index = NULL,
    indexName = NULL,
    mode = "MySQL",
    tempFileName = "temp.upload.csv"
    
){
    ############################
    ## Helper function
    doQuery <- function(
        user = "db.user",
        password = "db.upload.pwd",
        host = "host",
        port = 6008,
        dbname = "primDataDB",
        query = "mysql db query",
        #existingAccessFileName = existingAccessFileName
        resOut = FALSE
    ){
        dbDB <- DBI::dbConnect(
            drv = RMySQL::MySQL(),
            user = user,
            password = password,
            host = host,
            port = port,
            dbname = dbname
        )
        
        tryCatch(res <- DBI::dbGetQuery(dbDB, query), error = function(c) {
            c$message <- stop(paste0("Error in ", query, "."))
        })
        
        
        DBI::dbDisconnect(dbDB)
        if (resOut){
            return(res)
        }
        
    }
    
    ###########################################################################
    ## save table locally for in file upload                                 ##
    
    data.table::fwrite(df.data, tempFileName, sep = ",", quote = TRUE, na = "NULL")
    rm(df.data)
    
    ##                                                                       ##
    ###########################################################################
    
    ## Drop existing table if exists
    
    query1 <- paste0("DROP TABLE IF EXISTS ", dbTableName, ";\n")
    
    doQuery(
        user = user,
        password = password,
        host = host,
        port = port,
        dbname = prim.data.db,
        query = query1,
        #existingAccessFileName = existingAccessFileName
        resOut = FALSE
    )
    
    
    query2 <- paste0(
        #query,
        "CREATE TABLE IF NOT EXISTS ",
        dbTableName,
        " (gene VARCHAR(100) CHARACTER SET latin1 COLLATE latin1_swedish_ci, cellID VARCHAR(100) CHARACTER SET latin1 COLLATE latin1_swedish_ci, lg10Expr DECIMAL(6,3) NULL DEFAULT NULL, row_names INT(10) NOT NULL AUTO_INCREMENT,PRIMARY KEY (row_names)); "
    )
    
    doQuery(
        user = user,
        password = password,
        host = host,
        port = port,
        dbname = prim.data.db,
        query = query2,
        #existingAccessFileName = existingAccessFileName
        resOut = FALSE
    )
    
    print("Data is being formated. This may take a few minutes for larger datasets.")
    
    ## infile upload
    query3 <- paste0(
        #query,
        "LOAD DATA LOCAL INFILE '",
        tempFileName,
        "' INTO TABLE ",
        dbTableName,
        " FIELDS TERMINATED BY ',' ENCLOSED BY '\"' LINES TERMINATED BY '\n' IGNORE 1 LINES (gene, cellID, lg10Expr, row_names);"
    )
    
    
    doQuery(
        user = user,
        password = password,
        host = host,
        port = port,
        dbname = prim.data.db,
        query = query3,
        #existingAccessFileName = existingAccessFileName
        resOut = FALSE
    )
    
    ## alter and index
    ## (an ALTER TABLE ... ADD UNIQUE(row_names) on the primary key was removed: it rebuilt the whole table)
    
    
    query5 <- paste0(
        #query,
        "CREATE INDEX idx_gene ON ", dbTableName, " (gene);"
    )
    
    doQuery(
        user = user,
        password = password,
        host = host,
        port = port,
        dbname = prim.data.db,
        query = query5,
        #existingAccessFileName = existingAccessFileName
        resOut = FALSE
    )
    unlink(tempFileName)
    print("Data loaded infile.")
}


## Done                                                                      ##
###############################################################################


