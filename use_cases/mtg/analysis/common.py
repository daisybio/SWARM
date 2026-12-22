"""Shared h5ad readers (used by the BRCA scripts 132, 133 and 139).

All readers use h5py and read only the columns/obsm tables they need; nothing here calls
sc.read_h5ad. Inputs are read-only.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

SEED = 0
DONORS = ["015", "023", "040"]
HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"

DATA_ROOT = "/path/to/scratch/data"
SCRATCH = "/path/to/scratch"
REF015 = f"{SCRATCH}/ref015.h5ad"
REF015_NFS = ("/path/to/swarm_data/02_processed_data/human_brain_alzheimers/"
              "middle_temporal_gyrus_single_nucleus_rna/H21.33.015_SEAAD_MTG_RNAseq_final-nuclei.2026-06-22/"
              "H21.33.015_SEAAD_MTG_RNAseq_final-nuclei.2026-06-22_prepro.h5ad")
NETWORK_SYMBOLS = ("/path/to/swarm_data/02_processed_data/human_brain_alzheimers/"
                   "middle_temporal_gyrus_network/temporal_lobe_symbols_network.csv")
NETWORK_ENTREZ = ("/path/to/swarm_data/01_raw_data/human_brain_alzheimers/"
                  "middle_temporal_gyrus_network/temporal_lobe_top.gz")
WORK = SCRATCH  # where the large network extracts live (tf_edges.csv, ...)

NON_NEURONAL = ["Oligodendrocyte", "Astrocyte", "Microglia-PVM", "OPC", "Endothelial", "VLMC"]
GLIAL = ["Oligodendrocyte", "Astrocyte", "Microglia-PVM", "OPC"]
# MERFISH cell_type -> reference / tangram_ct name
TO_REF = {"Microglia-PVM": "Immune", "VLMC": "VLMC & Perivascular"}
REF_NON_NEURONAL = [TO_REF.get(c, c) for c in NON_NEURONAL]

LAYERS = ["L1", "L2_3", "L4", "L5", "L6", "WM"]


def parser(desc: str) -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=desc)
    p.add_argument("--data-root", default=DATA_ROOT, help="directory holding mtg_h21_<d>_<ver>/ (default: %(default)s)")
    p.add_argument("--out", default=str(RESULTS), help="output directory for tables (default: %(default)s)")
    return p


def h5ad_path(root: str, d: str, ver: str) -> str:
    return f"{root}/mtg_h21_{d}_{ver}/mtg_h21_{d}_{ver}_swarm_tool.h5ad"


def geojson_path(root: str, d: str, ver: str) -> str:
    return f"{root}/mtg_h21_{d}_{ver}/hexagons.geojson"


def _dec(a: np.ndarray) -> np.ndarray:
    if a.dtype.kind in "OS":
        return np.array([x.decode() if isinstance(x, bytes) else x for x in a], dtype=object)
    return a


def read_col(g) -> np.ndarray:
    """obs/var column; categoricals become object arrays with None for missing (codes < 0)."""
    if isinstance(g, h5py.Group):
        cats = _dec(g["categories"][:])
        codes = g["codes"][:]
        out = np.asarray(cats, dtype=object)[np.clip(codes, 0, None)]
        out[codes < 0] = None
        return out
    return _dec(g[:])


def read_obs(f: h5py.File, cols) -> pd.DataFrame:
    o = f["obs"]
    df = pd.DataFrame({c: read_col(o[c]) for c in cols})
    df.index = read_col(o[o.attrs["_index"]])
    return df


def read_var(f: h5py.File, cols=()) -> pd.DataFrame:
    v = f["var"]
    df = pd.DataFrame({c: read_col(v[c]) for c in cols})
    df.index = read_col(v[v.attrs["_index"]])
    return df


def read_X(f: h5py.File, key: str = "X", rows=None, cols=None, chunk: int = 4000) -> np.ndarray:
    """Dense X (or a layer) as float32; optional column subset (sorted indices)."""
    X = f[key]
    n = X.shape[0]
    if cols is None:
        out = np.empty(X.shape, np.float32)
        for i in range(0, n, chunk):
            out[i:i + chunk] = X[i:i + chunk]
    else:
        cols = np.asarray(cols)
        order = np.argsort(cols)
        sc = cols[order]
        out = np.empty((n, len(cols)), np.float32)
        for i in range(0, n, chunk):
            blk = X[i:i + chunk, :]  # contiguous row block, column-slice in memory
            out[i:i + chunk, order] = blk[:, sc]
    if rows is not None:
        out = out[rows]
    return out


def obsm_frame(f: h5py.File, key: str) -> pd.DataFrame:
    g = f["obsm"][key]
    if isinstance(g, h5py.Dataset):
        return pd.DataFrame(g[:])
    cols = [c.decode() if isinstance(c, bytes) else c for c in g.attrs["column-order"]]
    return pd.DataFrame({c: g[c][:] for c in cols})


def load_meta(root: str, d: str, ver: str) -> dict:
    with open(geojson_path(root, d, ver)) as fh:
        return json.load(fh)["meta"]


def layer_label(raw: np.ndarray) -> np.ndarray:
    """Layer_annotation: '' = white matter ('WM'), None = not annotated."""
    out = np.array([None if x is None else ("WM" if x == "" else x) for x in raw], dtype=object)
    return out


def is_neuron(cell_type: np.ndarray) -> np.ndarray:
    return ~pd.Series(cell_type).isin(NON_NEURONAL).values


def class_masks(obs: pd.DataFrame) -> dict[str, np.ndarray]:
    cls = obs["Class"].astype(str).values
    ct = obs["cell_type"].astype(str).values
    return {
        "GABAergic neurons": cls == "Neuronal: GABAergic",
        "Glutamatergic neurons": cls == "Neuronal: Glutamatergic",
        "Oligodendrocytes": ct == "Oligodendrocyte",
        "Astrocytes": ct == "Astrocyte",
        "Microglia": ct == "Microglia-PVM",
    }


def rank_columns(M: np.ndarray, chunk: int = 500) -> np.ndarray:
    """Average ranks per column (ties averaged), in column chunks of <= `chunk`."""
    from scipy.stats import rankdata
    R = np.empty(M.shape, np.float64)
    for j in range(0, M.shape[1], chunk):
        R[:, j:j + chunk] = rankdata(M[:, j:j + chunk], axis=0)
    return R


def auroc_from_ranks(R: np.ndarray, mask: np.ndarray) -> np.ndarray:
    n1 = int(mask.sum()); n0 = len(mask) - n1
    return (R[mask].sum(0) - n1 * (n1 + 1) / 2) / (n1 * n0)


def auroc(x: np.ndarray, mask: np.ndarray) -> float:
    from scipy.stats import rankdata
    return float(auroc_from_ranks(rankdata(x)[:, None], mask)[0])


def eta2(values: np.ndarray, labels: np.ndarray) -> float:
    """Share of variance explained by a grouping (between-group SS / total SS)."""
    s = pd.DataFrame({"v": values, "l": labels})
    gm = s.v.mean()
    g = s.groupby("l").v
    ssb = ((g.mean() - gm) ** 2 * g.size()).sum()
    sst = ((s.v - gm) ** 2).sum()
    return float(ssb / sst) if sst > 0 else np.nan


def pearson_cols(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """Column-wise Pearson r between two equally shaped matrices."""
    A = A - A.mean(0); B = B - B.mean(0)
    with np.errstate(invalid="ignore", divide="ignore"):
        return (A * B).sum(0) / np.sqrt((A ** 2).sum(0) * (B ** 2).sum(0))


def write(df: pd.DataFrame, out: str, name: str, index: bool = False) -> None:
    Path(out).mkdir(parents=True, exist_ok=True)
    p = Path(out) / name
    df.to_csv(p, sep="\t", index=index, float_format="%.6g")
    print(f"wrote {p} ({len(df)} rows)")


def threads_note() -> None:
    if os.environ.get("OMP_NUM_THREADS") is None:
        os.environ["OMP_NUM_THREADS"] = "2"
