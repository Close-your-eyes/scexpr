from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scvi
from scipy import sparse

scvi.settings.seed = 42

# Input: genes × cells. Use .T below to obtain cells × genes.
counts = pd.read_csv("counts.csv", index_col=0)
meta = pd.read_csv("cells.csv", index_col=0)

counts.index = counts.index.astype(str)
counts.columns = counts.columns.astype(str)
meta.index = meta.index.astype(str)

if not counts.index.is_unique or not counts.columns.is_unique:
    raise ValueError("Gene IDs and cell IDs must be unique.")
if not meta.index.is_unique:
    raise ValueError("Metadata cell IDs must be unique.")
if "batch" not in meta.columns:
    raise ValueError("cells.csv needs a 'batch' column.")

# Align metadata by cell ID, never by its original row order.
missing = counts.columns.difference(meta.index)
if len(missing):
    raise ValueError(f"Missing metadata for {len(missing)} cells.")

meta = meta.loc[counts.columns].copy()
if meta["batch"].isna().any():
    raise ValueError("Some cells have missing batch labels.")
meta["batch"] = meta["batch"].astype("category")

x = counts.T.to_numpy(dtype=np.float64)
if (
    not np.isfinite(x).all()
    or (x < 0).any()
    or not np.equal(x, np.floor(x)).all()
):
    raise ValueError("Expected finite, nonnegative integer UMI counts.")
if (x.sum(axis=1) == 0).any():
    raise ValueError("Remove cells with zero total UMI counts.")

adata = ad.AnnData(
    X=sparse.csr_matrix(x.astype(np.float32)),
    obs=meta,
    var=pd.DataFrame(index=counts.index),
)
del counts, x

# Remove unexpressed genes.
sc.pp.filter_genes(adata, min_counts=1)

# Optional feature selection, performed on raw counts.
if adata.n_vars > 3000:
    sc.pp.highly_variable_genes(
        adata,
        flavor="seurat_v3",
        n_top_genes=3000,
        batch_key="batch",
        subset=True,
    )

# X still contains raw counts.
scvi.model.SCVI.setup_anndata(adata, batch_key="batch")

model = scvi.model.SCVI(
    adata,
    n_latent=20,
    n_layers=2,
    gene_likelihood="nb",
)
model.train(max_epochs=400, early_stopping=True)

# Export the embedding used for clustering and visualization.
z = model.get_latent_representation()
adata.obsm["X_scVI"] = z

out = Path("scvi_output")
out.mkdir(exist_ok=False)  # Choose a new name if this already exists.

pd.DataFrame(
    z,
    index=adata.obs_names,
    columns=[f"scVI_{i + 1}" for i in range(z.shape[1])],
).to_csv(out / "scvi_latent.csv", index_label="cell_id")

model.save(str(out / "model"))
adata.write_h5ad(out / "cells.h5ad")