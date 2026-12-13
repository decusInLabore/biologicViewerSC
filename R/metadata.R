###############################################################################
## Cell metadata / coordinate table and viewer parameters                    ##
###############################################################################

#' Embedding coordinates of all reductions, with viewer column names
#'
#' UMAP and tSNE columns are named `UMAP_1`, `UMAP_2`, `TSNE_1`, ... whatever
#' the Seurat version (Seurat 5 uses lower-case keys such as `umap_1`). The
#' viewer opens on `UMAP_1` / `UMAP_2`.
#' @noRd
reductionCoordinates <- function(obj) {
    reds <- names(obj@reductions)
    if (length(reds) == 0) return(NULL)
    out <- lapply(reds, function(r) {
        e <- SeuratObject::Embeddings(obj, reduction = r)
        if (nrow(e) == 0) return(NULL)
        e <- as.data.frame(e[colnames(obj), , drop = FALSE])
        cn <- gsub("\\.", "_", colnames(e))
        cn <- sub("^umap_([0-9]+)$", "UMAP_\\1", cn, ignore.case = TRUE)
        cn <- sub("^tsne_([0-9]+)$", "TSNE_\\1", cn, ignore.case = TRUE)
        cn <- sub("^pc_([0-9]+)$", "PC_\\1", cn, ignore.case = TRUE)
        colnames(e) <- cn
        e
    })
    out <- out[!vapply(out, is.null, TRUE)]
    if (length(out) == 0) return(NULL)
    do.call(cbind, out)
}

#' Prepare the meta data of a Seurat object for the viewer
#'
#' Factors become character, dots in column names become underscores, and a
#' `cellID` column with the unchanged cell names is added.
#' @noRd
cleanMetaData <- function(md) {
    for (i in seq_along(md)) if (is.factor(md[[i]])) md[[i]] <- as.character(md[[i]])
    names(md) <- gsub("\\.", "_", names(md))
    md <- md[, !duplicated(names(md)), drop = FALSE]
    md[["cellID"]] <- rownames(md)
    md
}

#' Create the cell coordinate and meta data table
#'
#' Combines the cell meta data and the embeddings of all reductions into one
#' table with one row per cell. This is the coordinate table of the viewer.
#'
#' @param obj A Seurat object.
#' @param params Unused; kept for backward compatibility.
#' @param dropPattern Regular expression of column names to leave out. Default
#'   `"^integrated_"`.
#'
#' @return A `data.frame` with a `cellID` column (unchanged cell names), all
#'   meta data columns (dots replaced by underscores, factors as character)
#'   and the embedding columns (`UMAP_1`, `UMAP_2`, `PC_1`, ...).
#' @export
createDfCoord <- function(obj, params = NULL, dropPattern = "^integrated_") {
    md <- cleanMetaData(obj@meta.data)
    if (!"sampleID" %in% names(md) && "orig_ident" %in% names(md)) md[["sampleID"]] <- md[["orig_ident"]]
    emb <- reductionCoordinates(obj)
    if (!is.null(emb)) {
        clash <- toupper(names(emb)) %in% toupper(names(md))
        names(emb)[clash] <- paste0(names(emb)[clash], "_B")
        md <- cbind(md, emb)
    }
    ## column names that only differ in case clash in MySQL
    dup <- duplicated(toupper(names(md)))
    names(md)[dup] <- paste0(names(md)[dup], "_B")
    if (!is.null(dropPattern)) md <- md[, !grepl(dropPattern, names(md)), drop = FALSE]
    md <- md[, c("cellID", setdiff(names(md), "cellID")), drop = FALSE]
    rownames(md) <- NULL
    md
}

#' Look for a hex colour column that belongs to a category column
#' @noRd
colourPartner <- function(cn, md) {
    cand <- unique(c(paste0(cn, "Color"), paste0(cn, "_color"), paste0(cn, "_colour"), sub("Name$", "Color", cn)))
    cand <- cand[cand != cn & cand %in% names(md)]
    for (pc in cand) {
        d <- unique(md[, c(cn, pc)])
        if (!anyDuplicated(d[[cn]]) && all(grepl("^#[0-9A-Fa-f]{6}", d[[pc]]))) {
            v <- as.character(d[[pc]]); names(v) <- as.character(d[[cn]])
            return(v)
        }
    }
    NULL
}

#' Default colours for one category column
#' @noRd
categoryColours <- function(cn, md, groupCols = c("sample_group", "sampleGroup", "group", "condition")) {
    ## 1. an existing colour column (sampleColor, clusterColor, <col>_color, ...)
    v <- colourPartner(cn, md)
    if (!is.null(v)) return(v)
    x <- md[[cn]]
    lv <- if (is.numeric(x)) as.character(sort(unique(x))) else unique(as.character(x))
    lv <- lv[!is.na(lv)]
    if (cn == "seurat_clusters") lv <- as.character(sort(as.numeric(lv)))
    ## 2. samples: shades of the sample-group colour
    if (cn == "sampleName") {
        gc <- intersect(groupCols, names(md))
        if (length(gc) > 0) {
            tab <- unique(md[, c(gc[1], cn)])
            if (!anyDuplicated(tab[[cn]]) && length(unique(tab[[gc[1]]])) < length(lv)) {
                groups <- unique(as.character(tab[[gc[1]]]))
                base <- crickGroupPalette(length(groups)); names(base) <- groups
                v <- unlist(lapply(groups, function(g) {
                    s <- as.character(tab[[cn]][tab[[gc[1]]] == g])
                    stats::setNames(crickSampleShades(base[[g]], length(s)), s)
                }))
                return(v[lv])
            }
        }
    }
    ## 3. Crick palette (one level: black)
    v <- if (length(lv) == 1) "#000000" else crickGroupPalette(length(lv))
    names(v) <- lv
    v
}

#' Scan a Seurat object for viewer display options
#'
#' Creates the parameter list that controls the menus and default colours of
#' the viewer. Review and edit it before building the app, for example to
#' change colours (`params$catColorList$sampleName["WT"] <- "#3264B9"`) or the
#' order of the split options.
#'
#' Default colours: existing colour columns win (`sampleColor` for
#' `sampleName`, `clusterColor` for `clusterName`, or any one-to-one
#' `<column>Color` / `<column>_color` column). Samples are shaded within their
#' sample group if a `sample_group` / `group` / `condition` column exists. All
#' other categories get colours from the Crick palette ([crickGroupPalette()]).
#'
#' @param obj A Seurat object.
#' @param NmaxSplit Columns with fewer than this many distinct values are
#'   offered as "split plots by" options. Default 25.
#' @param NcatColorMax Columns with fewer than this many distinct values get a
#'   category colour list. Default 40.
#'
#' @return A list with elements `x_axis`, `y_axis`, `splitPlotsBy`,
#'   `colorPlotsBy` (named character vectors: names are shown in the app,
#'   values are column names) and `catColorList` (one named colour vector per
#'   category column).
#' @export
#' @examples
#' \dontrun{
#' params <- scanObjParams(OsC)
#' params$splitPlotsBy
#' }
scanObjParams <- function(obj, NmaxSplit = 25, NcatColorMax = 40) {
    firstup <- function(x) { substr(x, 1, 1) <- toupper(substr(x, 1, 1)); x }
    md <- cleanMetaData(obj@meta.data)
    md[["cellID"]] <- NULL
    md[["all"]] <- "all"
    emb <- reductionCoordinates(obj)

    ## ---- x / y axis options ----------------------------------------------
    allOptions <- unique(c(names(md), names(emb)))
    allOptions <- allOptions[allOptions != "all"]
    U <- toupper(allOptions)
    first <- c(
        grep("^UMAP_", U), grep("UMAP", U), grep("^TSNE_", U), grep("TSNE", U),
        grep("SAMPLENAME", U), grep("CLUSTERNAME", U), grep("CLUSTERTEST", U),
        grep("^PC_", U), grep("DM_PSEUDOTIME", U), grep("^META_", U),
        grep("NFEATURE", U), grep("PERCENT", U), grep("NCOUNT", U)
    )
    first <- unique(first)
    XYsel <- c(allOptions[first], sort(allOptions[-first]))
    if (length(first) == 0) XYsel <- sort(allOptions)
    names(XYsel) <- vapply(gsub("_", " ", XYsel), firstup, "")
    params <- list(
        x_axis = c("log10 Expr" = "lg10Expr", XYsel),
        y_axis = c("log10 Expr" = "lg10Expr", XYsel)
    )

    ## ---- split options ----------------------------------------------------
    nUnique <- vapply(md, function(x) length(unique(x)), 1L)
    split <- names(nUnique)[nUnique < NmaxSplit]
    split <- split[!grepl("^orig_|sampleID|old_ident|hmIdent|color|colour", split, ignore.case = TRUE)]
    split <- split[order(nUnique[split])]
    Nsamples <- if ("sampleName" %in% names(md)) length(unique(md$sampleName)) else 0
    head <- if (Nsamples > 3 || nrow(md) < 5000) {
        c("all", "sampleName", grep("^meta_", split, ignore.case = TRUE, value = TRUE), "clusterName", "subClusterName")
    } else {
        c("sampleName", grep("^meta_", split, ignore.case = TRUE, value = TRUE), "all", "clusterName", "subClusterName")
    }
    head <- intersect(unique(head), split)
    split <- c(head, setdiff(split, head))
    nm <- sub("^meta_", "", split, ignore.case = TRUE)
    nm[split == "sampleName"] <- "Sample Name"
    nm[split == "clusterName"] <- "Cluster Name"
    nm[split == "all"] <- "None"
    names(split) <- vapply(nm, firstup, "")
    params$splitPlotsBy <- split

    ## ---- colour options ---------------------------------------------------
    colorBy <- sort(names(md))
    colorBy <- colorBy[!grepl("^(UMAP|TSNE|PC_)", colorBy, ignore.case = TRUE) &
                       !toupper(colorBy) %in% c("ORIG_IDENT", "CELLID")]
    colorBy <- c("lg10Expr", colorBy)
    nm <- colorBy
    nm[nm == "all"] <- "Uniform"
    nm[nm == "lg10Expr"] <- "log10 Expr"
    nm <- vapply(gsub("_", " ", nm), firstup, "")
    nm <- sub("^NFeature", "nFeature", sub("^NCount", "nCount", nm))
    names(colorBy) <- nm
    params$colorPlotsBy <- colorBy

    ## ---- category colours -------------------------------------------------
    numCols <- names(md)[vapply(md, is.numeric, TRUE)]
    catCols <- colorBy[!colorBy %in% c("lg10Expr", numCols) & colorBy %in% names(md)]
    catCols <- catCols[nUnique[catCols] < NcatColorMax | catCols %in% c("sampleName", "clusterName")]
    if ("seurat_clusters" %in% names(md) && !"seurat_clusters" %in% catCols) catCols <- c(catCols, seurat_clusters = "seurat_clusters")
    params$catColorList <- stats::setNames(lapply(catCols, categoryColours, md = md), catCols)
    params
}

#' Write the menu and colour parameter files of the app
#'
#' Writes `parameters/menuParameters.txt` and `parameters/colorParameters.txt`
#' into the app folder `<projectPath>/<project_id>_app/`. Colours can be
#' changed later by editing `colorParameters.txt` (column `colSel`, hex
#' colours) and restarting the app.
#'
#' @param project_id Project id; the app folder is `<project_id>_app`.
#' @param projectPath Folder that contains the app folder.
#' @param params Parameter list from [scanObjParams()].
#' @param menuParametersFN,colorParametersFN File names.
#' @return Invisibly, the paths of the two files.
#' @export
writeAppParameterFiles <- function(project_id = "testApp", projectPath = "./", params,
                                   menuParametersFN = "menuParameters.txt",
                                   colorParametersFN = "colorParameters.txt") {
    outDir <- file.path(projectPath, paste0(project_id, "_app"), "parameters")
    dir.create(outDir, recursive = TRUE, showWarnings = FALSE)
    menuList <- params[names(params) != "catColorList"]
    dfM <- do.call(rbind, lapply(names(menuList), function(n) {
        v <- menuList[[n]]
        data.frame(menuName = n, colOption = unname(v), colOptionName = names(v) %||% unname(v),
                   colSel = unname(v), displayOrder = seq_along(v), stringsAsFactors = FALSE)
    }))
    dn <- c(x_axis = "Choose a X-axis", y_axis = "Choose a Y-axis",
            splitPlotsBy = "Split Plots By", colorPlotsBy = "Color Plots By")
    dfM$displayName <- ifelse(dfM$menuName %in% names(dn), dn[dfM$menuName], dfM$menuName)
    dfM <- dfM[, c("menuName", "displayName", "colOption", "colOptionName", "colSel", "displayOrder")]
    fM <- file.path(outDir, menuParametersFN)
    utils::write.table(dfM, fM, row.names = FALSE, sep = "\t")

    colorList <- params$catColorList
    colorList <- colorList[lengths(colorList) < 1000]
    dfC <- do.call(rbind, lapply(names(colorList), function(n) {
        v <- colorList[[n]]
        data.frame(menuName = n, colOption = names(v), colOptionName = gsub("_", " ", names(v)),
                   colSel = unname(v), displayOrder = seq_along(v), stringsAsFactors = FALSE)
    }))
    fC <- file.path(outDir, colorParametersFN)
    utils::write.table(dfC, fC, row.names = FALSE, sep = "\t")
    bvscMessage("  parameter files written to ", outDir)
    invisible(c(fM, fC))
}

`%||%` <- function(a, b) if (is.null(a)) b else a

#' Add columns of a data frame to the Seurat meta data
#'
#' @param obj A Seurat object.
#' @param dfAdd A data frame whose row names are cell names of `obj`.
#' @return The Seurat object with the added meta data columns.
#' @export
addDf2seuratMetaData <- function(obj, dfAdd) {
    dfAdd <- as.data.frame(dfAdd)
    missing <- setdiff(colnames(obj), rownames(dfAdd))
    if (length(missing) == length(colnames(obj))) stop("No row names of dfAdd match the cell names.", call. = FALSE)
    Seurat::AddMetaData(obj, metadata = dfAdd[intersect(colnames(obj), rownames(dfAdd)), , drop = FALSE])
}
