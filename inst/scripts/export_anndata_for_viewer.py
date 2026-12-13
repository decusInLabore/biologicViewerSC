#!/usr/bin/env python3
"""Export an AnnData (.h5ad) object for biologicViewerSC.

Writes a folder that the R function biologicViewerSC::seuratFromAnndataExport()
turns into a Seurat object, which then goes into the normal viewer workflow
(scanObjParams() -> seuratObjectToLocalViewer() / seuratObjectToViewer()).

Only needs: anndata, numpy, pandas, scipy (and geosketch for --sketch).
No rpy2 / anndata2ri / SeuratDisk needed.

Output folder:
    matrix.mtx.gz        genes x cells, raw counts (or normalised values, see --x-is-normalised)
    features.tsv.gz      gene names (one per line, matrix row order)
    barcodes.tsv.gz      cell names (one per line, matrix column order)
    obs.csv.gz           cell meta data (index = cell names)
    embedding_<NAME>.csv.gz  one per embedding; columns <NAME>_1, <NAME>_2, ...
    export_info.json     what was exported

Examples:
    python export_anndata_for_viewer.py data.h5ad viewer_export \\
        --counts-layer counts --embedding X_umap:UMAP --embedding X_pca:PC --n-pcs 30

    # 50,000-cell geosketch of a large object (balanced rare cell types, fast app)
    python export_anndata_for_viewer.py big.h5ad viewer_export --sketch 50000 --sketch-basis X_pca
"""
import argparse
import gzip
import json
import os
import sys

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("h5ad", help="input .h5ad file")
    p.add_argument("outdir", help="output folder (created)")
    p.add_argument("--counts-layer", default="counts",
                   help="layer with raw counts (default 'counts'); if missing, X is used")
    p.add_argument("--x-is-normalised", action="store_true",
                   help="the exported matrix is already log-normalised (R then skips NormalizeData)")
    p.add_argument("--embedding", action="append", default=None, metavar="OBSM_KEY:NAME",
                   help="embedding to export, e.g. X_umap:UMAP (repeatable). Default: X_umap:UMAP, "
                        "X_tsne:TSNE, X_pca:PC where present. The app opens on UMAP_1 / UMAP_2.")
    p.add_argument("--n-pcs", type=int, default=30, help="number of PCs to keep (default 30)")
    p.add_argument("--sketch", type=int, default=0, help="geosketch to this many cells (0 = all cells)")
    p.add_argument("--sketch-basis", default="X_pca", help="obsm key the sketch is drawn on (default X_pca)")
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--drop-obs", nargs="*", default=[], help="obs columns not to export")
    return p.parse_args(argv)


def main(argv=None):
    a = parse_args(argv)
    import anndata as ad

    adata = ad.read_h5ad(a.h5ad)
    print(f"read {a.h5ad}: {adata.n_obs:,} cells x {adata.n_vars:,} genes")

    if a.sketch and adata.n_obs > a.sketch:
        from geosketch import gs
        X = np.asarray(adata.obsm[a.sketch_basis])
        idx = sorted(gs(X, a.sketch, replace=False, seed=a.seed))
        adata = adata[idx].copy()
        print(f"geosketch: {adata.n_obs:,} cells drawn on {a.sketch_basis}")

    if a.counts_layer in adata.layers:
        M, source = adata.layers[a.counts_layer], f"layers['{a.counts_layer}']"
    else:
        M, source = adata.X, "X"
        print(f"layer '{a.counts_layer}' not found: exporting X")
    M = sp.csc_matrix(M) if not sp.issparse(M) else M.tocsc()

    os.makedirs(a.outdir, exist_ok=True)
    with gzip.open(os.path.join(a.outdir, "matrix.mtx.gz"), "wb") as f:
        scipy.io.mmwrite(f, M.T.tocoo())                     # genes x cells, like 10x
    pd.Series(adata.var_names.astype(str)).to_csv(os.path.join(a.outdir, "features.tsv.gz"), index=False, header=False)
    pd.Series(adata.obs_names.astype(str)).to_csv(os.path.join(a.outdir, "barcodes.tsv.gz"), index=False, header=False)

    obs = adata.obs.drop(columns=[c for c in a.drop_obs if c in adata.obs.columns]).copy()
    for c in obs.columns:                                     # categories / booleans as text
        if isinstance(obs[c].dtype, pd.CategoricalDtype) or obs[c].dtype == bool or obs[c].dtype == object:
            obs[c] = obs[c].astype(str)
    obs.index = obs.index.astype(str)
    obs.to_csv(os.path.join(a.outdir, "obs.csv.gz"), index_label="cellID_index")

    emb = a.embedding or [k for k in ("X_umap:UMAP", "X_tsne:TSNE", "X_pca:PC") if k.split(":")[0] in adata.obsm]
    written = []
    for spec in emb:
        key, name = spec.split(":") if ":" in spec else (spec, spec.replace("X_", "").upper())
        if key not in adata.obsm:
            print(f"embedding {key} not found - skipped")
            continue
        E = np.asarray(adata.obsm[key])
        E = E[:, : a.n_pcs] if name == "PC" else E[:, :2]
        df = pd.DataFrame(E, index=adata.obs_names.astype(str), columns=[f"{name}_{i + 1}" for i in range(E.shape[1])])
        df.to_csv(os.path.join(a.outdir, f"embedding_{name}.csv.gz"), index_label="cellID_index")
        written.append({"obsm": key, "name": name, "dims": int(E.shape[1])})
    if not any(w["name"] == "UMAP" for w in written):
        print("WARNING: no embedding named UMAP - the app then opens on the first embedding")

    info = {"source": a.h5ad, "matrix": source, "x_is_normalised": bool(a.x_is_normalised),
            "n_cells": int(adata.n_obs), "n_genes": int(adata.n_vars), "embeddings": written,
            "sketch": int(a.sketch) if a.sketch else None}
    with open(os.path.join(a.outdir, "export_info.json"), "w") as f:
        json.dump(info, f, indent=2)
    print(f"written to {a.outdir}: {adata.n_obs:,} cells, {adata.n_vars:,} genes, embeddings "
          + ", ".join(w["name"] for w in written))
    return 0


if __name__ == "__main__":
    sys.exit(main())
