import scanpy as sc
import pandas as pd
import numpy as np
import scipy.sparse as sp
from scipy.io import mmwrite
import os
import sys

# Usage: python h5ad_to_seurat.py [input.h5ad] [output_dir]
inp = sys.argv[1] if len(sys.argv) > 1 else "/path/to/SWARM/backend/dgea/GSM6592049_M2_prepro.h5ad"
outdir = sys.argv[2] if len(sys.argv) > 2 else "/path/to/SWARM/backend/dgea/export_for_seurat"

os.makedirs(outdir, exist_ok=True)

adata = sc.read_h5ad(inp)

# Choice of matrix: prefer "counts" layer, then raw, then main X
X = None
if "counts" in adata.layers:
    X = adata.layers["counts"]
    print("Using adata.layers['counts']")
elif adata.raw is not None:
    X = adata.raw.X
    print("Using adata.raw.X")
else:
    X = adata.X
    print("Using adata.X")

# ensure sparse matrix in CSR format for efficient writing
if not sp.issparse(X):
    X = sp.csr_matrix(X)
else:
    X = X.tocsr()

# Raw counts are non-negative integers. Anything else (e.g. a CP10k + log1p X when the object has
# no counts layer and no .raw) is already normalised: dgea_draft.R must then use it as Seurat's
# "data" layer and skip NormalizeData, otherwise the matrix is normalised and log-transformed twice
# and fold changes shrink (BRCA M2 COL1A1 fibroblast vs malignant: 1.17 instead of ~2.6).
vals = X.data[: min(X.data.size, 1_000_000)]
is_counts = vals.size == 0 or (vals.min() >= 0 and np.allclose(vals, np.round(vals)))
matrix_kind = "counts" if is_counts else "lognorm"
if not is_counts and float(X.max()) > 50:
    sys.exit("Matrix is neither integer counts nor log-normalised (non-integer values with max > 50); "
             "provide a 'counts' layer or a log1p-normalised X.")
with open(os.path.join(outdir, "matrix_kind.txt"), "w") as fh:
    fh.write(matrix_kind + "\n")
print("Matrix kind:", matrix_kind)

# Seurat expects features x cells, so transpose if needed
X = X.T.tocsc()

mmwrite(os.path.join(outdir, "matrix.mtx"), X)

# features / genes
var = adata.raw.var if (adata.raw is not None and "counts" not in adata.layers) else adata.var
genes = var.index.to_series()
genes.to_csv(os.path.join(outdir, "genes.tsv"), sep="\t", header=False, index=False)

# barcodes / cells
pd.Series(adata.obs_names).to_csv(os.path.join(outdir, "barcodes.tsv"), sep="\t", header=False, index=False)

# cell metadata
obs = adata.obs.copy()

# convert categorical columns to string for better compatibility with Seurat
for col in obs.columns:
    if str(obs[col].dtype) == "category":
        obs[col] = obs[col].astype(str)

obs.to_csv(os.path.join(outdir, "metadata.csv"))

print("Wrote:", outdir)
print("matrix shape (features x cells):", X.shape)
