# biologicViewerSC

Create an interactive shiny viewer for a single-cell RNA-seq dataset from a
**Seurat object** (Seurat v3, v4 or v5) or an **AnnData (.h5ad)** file.

The viewer is a [golem](https://thinkr-open.github.io/golem/) shiny app with
feature plots, violin, ridge, density and bar plots, split and coloured by any
meta data column, free colour choice, PDF download and bookmarkable states. It
comes in two versions:

| | **SQLite version** | **MySQL/MariaDB version** |
|---|---|---|
| data | one file inside the app folder (`data/appDataDb.sqlite`) | tables on a database server |
| set-up | none: the app folder is self-contained | a database account that can create tables and users |
| deploy | copy the app folder | copy the small app folder; data stay on the server |
| best for | local use, sharing, small to medium datasets | large datasets, many apps, one central copy of the data |

## Examples

**Live example:** a single-cell vs single-nuclei comparison of a Neuroblastoma sample,
[Neuroblastoma FeatureView](https://biologic.crick.ac.uk/mdata/Neuroblastoma/html/FeatureView.html).

Test apps built with this version from the PBMC IFN-beta stimulation dataset (ifnb, 13,999 cells):
[SQLite version](https://bioinformatics.crick.ac.uk/shiny/users/boeings/PBMC_sqlite_optim_app/) ·
[MySQL version](https://bioinformatics.crick.ac.uk/shiny/users/boeings/PBMC_mysql_optim_app/).

| | |
|---|---|
| ![FeatureView: ISG15 expression on the UMAP, split by sample](man/figures/app_1_featureview_ISG15.png) | ![FeatureView: cells coloured by cell type, with colour pickers](man/figures/app_2_featureview_celltype.png) |
| *FeatureView: ISG15 expression, split by sample (CTRL / STIM)* | *Cells coloured by cell type; every colour can be changed* |
| ![Violin plots of ISG15 per cluster](man/figures/app_3_violin.png) | ![Ridge plots of ISG15 per cluster](man/figures/app_4_ridge.png) |
| *Violin plots: x-axis a category, y-axis expression* | *Ridge plots per cluster and sample* |

## Installation

```r
install.packages("remotes")
remotes::install_github("decusInLabore/biologicViewerSC", build_vignettes = TRUE)
## development branch (until it is merged into main):
## remotes::install_github("decusInLabore/biologicViewerSC", ref = "optim_2026_12", build_vignettes = TRUE)
```

This installs everything needed to build an app *and* to run it locally
(shiny, golem, DBI, RSQLite, RMySQL, ...). Building needs R >= 4.1 and
SeuratObject >= 5.0. The generated apps run on R >= 3.6.

## Example workflow

### Step 1: prepare the Seurat object and the display options

```r
library(Seurat)
library(biologicViewerSC)

## A processed Seurat object: normalised, with a UMAP
OsC <- SeuratObject::pbmc_small
OsC <- RunUMAP(OsC, dims = 1:10)

## Two meta data columns the viewer uses for samples and clusters
OsC$sampleName  <- as.character(OsC$groups)
OsC$clusterName <- paste0("C", OsC$RNA_snn_res.1)

## Display options (menus and colours); review and edit if needed
params <- scanObjParams(OsC)
```

### Step 2, option A: app with a SQLite file database

All data go into one file inside the app folder (`pbmcSmall_app/data/appDataDb.sqlite`).
No database server is needed; the folder is self-contained.

```r
seuratObjectToLocalViewer(
    params = params,
    project_id = "pbmcSmall",        # app folder: pbmcSmall_app
    projectPath = "./",
    OsC = OsC,
    geneDefault = "CD3E"             # optional; default: most widely detected gene
)
```

### Step 2, option B: app with a MySQL/MariaDB database

The data go into three tables on a database server; the app folder holds only
the app code and the connection file. You need an account that can create
tables in a database (schema) and create users with `SELECT` grants. The app
gets its own read-only user; the admin password is used only during the build
and is not stored.

```r
dbPassword <- readLines("~/secure/db_password.txt", n = 1)   # keep the password out of scripts

seuratObjectToViewer(
    params = params,
    project_id = "pbmcSmall",
    projectPath = "./",
    OsC = OsC,
    dataMode = "MySQL",
    host = "mysql.server.org",
    port = 3306,
    dbname = "sc_data",              # database (schema) for the tables
    db.user = "admin_user",
    db.pwd = dbPassword,
    appDomains = c("shiny.server.org", "10.%"),   # hosts the app connects from
    geneDefault = "CD3E"
)
rm(dbPassword)
```

### Step 3: run the app

**With `shiny::runApp()`** (R console, RStudio or a terminal):

```r
shiny::runApp("pbmcSmall_app")                                   # opens in the browser / RStudio viewer
shiny::runApp("pbmcSmall_app", port = 8080, launch.browser = FALSE)   # then open http://127.0.0.1:8080
```

```bash
Rscript -e 'shiny::runApp("pbmcSmall_app", port = 8080, launch.browser = TRUE)'
```

**In RStudio:**

1. *File > Open Project...* and choose `pbmcSmall_app/biologicViewerSCApp.Rproj`
   (or simply open the file `pbmcSmall_app/app.R`).
2. Open `app.R`; RStudio shows a **Run App** button above the editor.
3. Click **Run App**. The small arrow next to it chooses where the app opens:
   *Run in Window*, *Run in Viewer Pane* or *Run External* (your web browser).
4. Stop the app with the red stop sign in the console (or `Esc`).

The app must be started from its own folder (as `runApp()` and RStudio do),
so that it finds `data/connect/db.txt`. The MySQL version also needs network
access to the database server from the computer that runs the app.

**On a shiny server:** copy the whole app folder into the server's app
directory (for example `/srv/shiny-server/pbmcSmall_app`) and open
`https://<server>/pbmcSmall_app/`. Build directly into that directory by
setting `projectPath` to it.

The step-by-step guide (preparing the object, colours, deployment, both
database versions, AnnData input, troubleshooting) is in the vignette:

```r
vignette("biologicViewerSC")   # needs build_vignettes = TRUE at installation
```

or read the source on GitHub: [vignettes/biologicViewerSC.Rmd](vignettes/biologicViewerSC.Rmd).

## Which Seurat versions?

| object made with | assay class | what to do |
|---|---|---|
| Seurat v5 | `Assay5` | use it directly; split layers (after `split()`/integration) are joined automatically |
| Seurat v4 | `Assay` | use it directly |
| Seurat v3 | `Assay` | run `OsC <- UpdateSeuratObject(OsC)` once, then use it |

The viewer shows the log-normalised values of the `data` slot/layer of the
chosen assay (default `RNA`; set `assay = "SCT"` or another assay in
`buildViewerApp()`).

## AnnData (.h5ad) input

```bash
python $(Rscript -e 'cat(system.file("scripts", "export_anndata_for_viewer.py", package = "biologicViewerSC"))') \
    data.h5ad viewer_export --counts-layer counts --embedding X_umap:UMAP --embedding X_pca:PC
```

```r
OsC <- seuratFromAnndataExport("viewer_export", sampleNameColumn = "sample", clusterNameColumn = "leiden")
params <- scanObjParams(OsC)
seuratObjectToLocalViewer(params = params, project_id = "myData", projectPath = "./", OsC = OsC)
```

The script needs only anndata, numpy, pandas and scipy (geosketch for
`--sketch 50000`).

## Main functions

| function | purpose |
|---|---|
| `scanObjParams()` | menus and default colours from the object |
| `buildViewerApp()` | build an app (SQLite or MySQL) |
| `seuratObjectToLocalViewer()` / `seuratObjectToViewer()` | the same, with the argument names of earlier versions |
| `seuratFromAnndataExport()` | Seurat object from an AnnData export folder |
| `createDfExpr()`, `createDfCoord()`, `getExpressionMatrix()`, `selectDefaultGene()` | the tables written to the database |
| `crickGroupPalette()`, `crickSampleShades()` | default category colours |
| `createPowerpointPresentation()` | slides from viewer bookmark links |

## Development

`dev/REVIEW_2026-12.md` documents the code review and optimisation of
version 0.2.0; `dev/benchmark/` holds the before/after benchmark. Tests:
`devtools::test()` (the MySQL test runs when `BVSC_TEST_MYSQL_*` environment
variables point to a test database).

Contact: Stefan Boeing (stefan.boeing@crick.ac.uk), The Francis Crick Institute.
