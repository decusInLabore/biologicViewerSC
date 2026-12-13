# biologicViewerSC 0.2.0

## New
* `buildViewerApp()`: one build pipeline for the SQLite and the MySQL/MariaDB
  version; `seuratObjectToLocalViewer()` and `seuratObjectToViewer()` keep their
  arguments and call it.
* Seurat v5 objects (`Assay5`, including split layers) are supported; v3/v4
  objects (`Assay`) continue to work.
* AnnData input: `inst/scripts/export_anndata_for_viewer.py` +
  `seuratFromAnndataExport()`.
* `getExpressionMatrix()`, `selectDefaultGene()`, `crickGroupPalette()`,
  `crickSampleShades()`.
* Vignette with step-by-step SQLite and MySQL workflows; testthat suite.

## Faster
* Expression export from the sparse matrix (no dense copies): SQLite build of a
  14,000-cell dataset 570 s -> 13 s, peak memory 13.7 GB -> 2.4 GB.
* Single-transaction SQLite writes, `LOAD DATA LOCAL INFILE` for MySQL,
  indices after loading.
* App: cell table loaded once per process, one re-used database connection,
  plots built once per change: 5-9x faster updates.

## Fixed
* `createDfExpr()` used a global `OsC` and failed on Seurat v5 objects.
* Cell IDs are stored unchanged (no `-` -> `.` mangling); databases built
  with 0.1 still work.
* SQLite path in `db.txt` was broken for `projectPath` other than `"./"`.
* SQL built by pasting the gene name (injection); gene names are now checked
  and quoted.
* `scanObjParams()`: tSNE options lost, columns containing "all" relabelled,
  `cellID` offered as colour option.
* App: default axes for Seurat 5 (`umap_1`) and objects without UMAP;
  `markdown` dependency declared; app package renamed `biologicViewerSCApp`
  (no clash with the builder package); runs on R >= 3.6.
* Database user passwords no longer depend on R's random seed.
* Undeclared dependency on `biologicSeqTools2` removed.
* An existing app folder is no longer overwritten silently.

## Default colours
* Crick palette for new categories; existing `sampleColor` / `clusterColor`
  columns are used first.
