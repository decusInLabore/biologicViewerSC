# Single-cell viewer app

This folder is a shiny app (golem framework) created by the R package
[biologicViewerSC](https://github.com/decusInLabore/biologicViewerSC).

## Run it

```r
shiny::runApp("<this folder>")
```

or copy the whole folder to a shiny server.

## Folder contents

| path | content |
|---|---|
| `app.R` | start script (loads the app code with `pkgload::load_all()`) |
| `R/` | app code (modules, plotting, database access) |
| `data/connect/db.txt` | database connection: data mode (`SQLite` / `MySQL`), table names, default gene; for MySQL also host, port and the read-only app user and password. **Keep this folder non-public on disk.** |
| `data/appDataDb.sqlite` | SQLite version only: all data of the app |
| `parameters/menuParameters.txt` | menu options (axes, split and colour options) |
| `parameters/colorParameters.txt` | category colours; edit the `colSel` column (hex colours) and restart the app to change colours |

The "Download Color Selection" button in the app exports the colours currently
selected in the colour pickers in the format of `colorParameters.txt`.

## Requirements

R >= 3.6 with shiny, golem, pkgload, DBI, RSQLite (SQLite version) or RMySQL
(MySQL version), ggplot2, ggridges, colourpicker, DT, config, markdown, scales
and dplyr.
