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

Example: PBMC IFN-beta stimulation (ifnb, 13,999 cells), built with this package:
[SQLite version](https://bioinformatics.crick.ac.uk/shiny/users/boeings/PBMC_sqlite_optim_app/) ·
[MySQL version](https://bioinformatics.crick.ac.uk/shiny/users/boeings/PBMC_mysql_optim_app/).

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

## Quick start: SQLite version

```r
library(Seurat)
library(biologicViewerSC)

## 1. A processed Seurat object: normalised, with a UMAP
OsC <- SeuratObject::pbmc_small
OsC <- RunUMAP(OsC, dims = 1:10)

## 2. Two meta data columns the viewer uses for samples and clusters
OsC$sampleName  <- as.character(OsC$groups)
OsC$clusterName <- paste0("C", OsC$RNA_snn_res.1)

## 3. Display options (menus and colours); review and edit if needed
params <- scanObjParams(OsC)

## 4. Build the app
seuratObjectToLocalViewer(
    params = params,
    project_id = "pbmcSmall",        # app folder: pbmcSmall_app
    projectPath = "./",
    OsC = OsC,
    geneDefault = "CD3E"             # optional; default: most widely detected gene
)

## 5. Run it
shiny::runApp("pbmcSmall_app")
```

To publish it, copy the folder `pbmcSmall_app` to a shiny server.

## Quick start: MySQL/MariaDB version

You need an account on a MySQL/MariaDB server that can create tables in a
database (schema) and create users with `SELECT` grants. The app gets its own
read-only user; the admin password is used only during the build and is not
stored.

```r
dbPassword <- readLines("~/secure/db_password.txt", n = 1)   # keep the password out of scripts

seuratObjectToViewer(
    params = params,
    project_id = "pbmcSmall",
    projectPath = "/path/to/shiny/apps/",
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
