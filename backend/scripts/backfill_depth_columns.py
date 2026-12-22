#!/usr/bin/env python3
"""
Backfill the sequencing-depth columns `n_counts` and `n_genes` into a served dataset.

Why this exists
---------------
The served objects store CP10k+log1p values (every row of `X` sums to 1e4 after `expm1`), so the
library size of a spot is not recoverable from them. What the datasets do carry is
`obs['rna_count_based_density']`, Tangram's density prior; for the builtin BRCA object it is exactly
`X.sum(1) / X.sum()` of the *normalised* matrix, i.e. a transcriptome-complexity measure (Spearman
0.994 with the number of detected genes). It ranks with log10 nUMI at 0.990 but spans only 3.8x
where the real depth spans 134x (498 - 66,803 UMI per spot), so it can show depth on a map but is a
poor covariate and a misleading number.

Depth is not a nuisance one can ignore here: in GSE213688 section M2 the pathologist classes differ
by 3-5x in library size (mean log10 nUMI: tumour 4.28, fibrous stroma 3.76, inflamed stroma 3.52,
adipose 3.03), and many derived layers track per-spot detection strongly even within one class
(median |rho| with the density column: PROGENy pathways 0.51-0.59, ssGSEA 0.27-0.69, ligand-receptor
cosine 0.17-0.61). With the depth columns present, the Spatial Correlation tab can residualise on
them ("Adjust for sequencing depth", `adjust_depth=true`), the same way it already does for
cell-type composition.

What it writes
--------------
  obs['n_counts']  total UMI per spot (float64)
  obs['n_genes']   number of genes detected per spot (int64)
  uns['depth_columns_provenance']  one string per column saying where the number came from

Sources, in order: `X` itself when it holds integer counts; `raw.X` or `layers[<name>]` when one of
them does; otherwise the count matrix given with `--counts` (10x `filtered_feature_bc_matrix.h5` or
an `.h5ad`), matched by barcode / obs_names. Without any count source only `n_genes` is written
(the number of detected genes is the same whether the matrix is normalised or not).

The frontend reads per-spot properties from the dataset's `hexagons.geojson`, not from the h5ad, so
pass `--geojson` to add the two properties there as well (the file is patched per feature, by
barcode; `meta` - including the DGEA tables - is left untouched). Without it the columns are
available to the API (Spatial Correlation, adjustment) but do not appear as map attributes.

Examples
--------
    # builtin BRCA: counts come from the GEO matrix of the same section
    python3 backend/scripts/backfill_depth_columns.py \
        --adata backend/data/brca_visium/adata.h5ad \
        --counts <path>/GSM6592049_M2_filtered_feature_bc_matrix.h5 \
        --geojson backend/data/brca_visium/hexagons.geojson --backup

    # a dataset whose own X still holds counts
    python3 backend/scripts/backfill_depth_columns.py --adata <dir>/adata.h5ad --geojson <dir>/hexagons.geojson

Both files are edited in place (`--backup` keeps `<file>.bak-predepth`); `--dry-run` only reports.
"""

import argparse
import json
import os
import shutil
import sys
import time

import h5py
import numpy as np
import scipy.sparse as sp

_t0 = time.time()


def _log(msg: str) -> None:
    print(f"[{time.time() - _t0:6.1f}s] {msg}", flush=True)


def _csr(group: h5py.Group, shape) -> sp.csr_matrix:
    return sp.csr_matrix((group["data"][:], group["indices"][:], group["indptr"][:]), shape=tuple(shape))


def _read_matrix(group: h5py.Group) -> sp.csr_matrix:
    """X / raw.X / layers[k] of an h5ad as CSR (spots x genes)."""
    enc = group.attrs.get("encoding-type", "")
    if enc == "csr_matrix":
        return _csr(group, group.attrs["shape"])
    if enc == "csc_matrix":
        return sp.csc_matrix((group["data"][:], group["indices"][:], group["indptr"][:]),
                             shape=tuple(group.attrs["shape"])).tocsr()
    return sp.csr_matrix(np.asarray(group[:]))


def _barcodes(f: h5py.File) -> np.ndarray:
    idx_key = f["obs"].attrs.get("_index", "_index")
    raw = f["obs"][idx_key][:]
    return np.asarray([b.decode() if isinstance(b, bytes) else str(b) for b in raw], dtype=object)


def _is_counts(mat: sp.spmatrix) -> bool:
    if mat.nnz == 0:
        return False
    sample = mat.data[: min(mat.nnz, 200_000)]
    return bool(np.allclose(sample, np.round(sample)) and sample.min() >= 0)


def _load_external_counts(path: str, want: np.ndarray):
    """(n_counts, n_genes) for `want` barcodes from a 10x .h5 or an .h5ad with counts."""
    with h5py.File(path, "r") as g:
        if "matrix" in g and "barcodes" in g["matrix"]:          # 10x CellRanger h5
            m = g["matrix"]
            shape = tuple(m["shape"][:])                          # genes x spots
            X = sp.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=shape).T.tocsr()
            bc = np.asarray([b.decode() for b in m["barcodes"][:]], dtype=object)
        else:                                                     # h5ad: first of raw/X, layers/counts, layers/raw_counts, X with counts
            X = None
            for where in ("raw/X", "layers/counts", "layers/raw_counts", "X"):
                if where in g:
                    cand = _read_matrix(g[where])
                    if _is_counts(cand):
                        X = cand
                        break
            if X is None:
                raise SystemExit(f"--counts h5ad {path} holds no integer counts in raw/X, layers/counts, layers/raw_counts or X")
            bc = _barcodes(g)
    if not _is_counts(X):
        raise SystemExit(f"--counts matrix in {path} does not hold integer counts")
    pos = {b: i for i, b in enumerate(bc)}
    missing = [b for b in want if b not in pos]
    if missing:
        raise SystemExit(f"{len(missing)} of {len(want)} barcodes are not in --counts (first: {missing[:3]})")
    rows = np.array([pos[b] for b in want], dtype=np.int64)
    Xs = X[rows]
    return np.asarray(Xs.sum(axis=1)).ravel().astype(np.float64), np.diff(Xs.tocsr().indptr).astype(np.int64)


def _write_obs_column(f: h5py.File, name: str, values: np.ndarray) -> None:
    obs = f["obs"]
    if name in obs:
        del obs[name]
    ds = obs.create_dataset(name, data=values)
    ds.attrs["encoding-type"] = "array"
    ds.attrs["encoding-version"] = "0.2.0"
    order = [c.decode() if isinstance(c, bytes) else str(c) for c in obs.attrs.get("column-order", [])]
    if name not in order:
        order.append(name)
    obs.attrs["column-order"] = np.asarray(order, dtype=object)


def _write_uns_provenance(f: h5py.File, provenance: dict) -> None:
    uns = f["uns"]
    key = "depth_columns_provenance"
    if key in uns:
        del uns[key]
    grp = uns.create_group(key)
    grp.attrs["encoding-type"] = "dict"
    grp.attrs["encoding-version"] = "0.1.0"
    for k, v in provenance.items():
        ds = grp.create_dataset(k, data=np.asarray(str(v), dtype=object),
                                dtype=h5py.string_dtype(encoding="utf-8"))
        ds.attrs["encoding-type"] = "string"
        ds.attrs["encoding-version"] = "0.2.0"


def _patch_geojson(path: str, values: dict, backup: bool, dry_run: bool) -> None:
    """Add the new properties to every feature of hexagons.geojson, matched by barcode."""
    with open(path) as fh:
        gj = json.load(fh)
    feats = gj.get("features", [])
    hit = 0
    for feat in feats:
        props = feat.get("properties", {})
        bc = props.get("barcode")
        if bc is None or bc not in values:
            continue
        props.update(values[bc])
        hit += 1
    _log(f"geojson: {hit} of {len(feats)} features matched by barcode")
    if hit == 0:
        raise SystemExit("no geojson feature matched a barcode -- wrong file?")
    column_types = gj.setdefault("meta", {}).get("column_types")
    if isinstance(column_types, dict):
        for col in next(iter(values.values())):
            column_types[col] = "numeric"
    if dry_run:
        _log("dry run: geojson not written")
        return
    if backup:
        shutil.copy2(path, path + ".bak-predepth")
    tmp = path + ".tmp-depth"
    with open(tmp, "w") as fh:
        json.dump(gj, fh)
    os.replace(tmp, path)
    _log(f"geojson updated: {path}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--adata", required=True)
    ap.add_argument("--counts", help="10x filtered_feature_bc_matrix.h5 or .h5ad holding the raw counts")
    ap.add_argument("--geojson", help="dataset's hexagons.geojson, patched with the same columns")
    ap.add_argument("--backup", action="store_true", help="keep <file>.bak-predepth of every file written")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--force", action="store_true", help="overwrite columns that already exist")
    args = ap.parse_args()

    with h5py.File(args.adata, "r") as f:
        bc = _barcodes(f)
        existing = [c for c in ("n_counts", "n_genes") if c in f["obs"]]
        X = _read_matrix(f["X"])
        raw_counts, src = None, None
        if _is_counts(X):
            raw_counts, src = X, "X (integer counts)"
        else:
            for where in ("raw/X", "layers/counts", "layers/raw_counts"):
                if where in f:
                    cand = _read_matrix(f[where])
                    if _is_counts(cand):
                        raw_counts, src = cand, where
                        break
    _log(f"{args.adata}: {len(bc)} spots, {X.shape[1]} genes | existing depth columns: {existing or 'none'}")
    if existing and not args.force:
        raise SystemExit("columns already present; rerun with --force to overwrite")

    if raw_counts is not None:
        n_counts = np.asarray(raw_counts.sum(axis=1)).ravel().astype(np.float64)
        n_genes = np.diff(raw_counts.tocsr().indptr).astype(np.int64)
        prov = {"n_counts": src, "n_genes": src}
    elif args.counts:
        n_counts, n_genes = _load_external_counts(args.counts, bc)
        src = f"external counts: {os.path.basename(args.counts)}"
        prov = {"n_counts": src, "n_genes": src}
    else:
        n_counts = None
        n_genes = np.diff(X.tocsr().indptr).astype(np.int64)
        prov = {"n_genes": "nonzeros of the stored (normalised) X"}
        _log("WARNING: X is not counts and no --counts given -- writing n_genes only")

    if n_counts is not None:
        _log(f"n_counts: min {n_counts.min():.0f} median {np.median(n_counts):.0f} max {n_counts.max():.0f} "
             f"(max/min {n_counts.max() / max(n_counts.min(), 1):.1f}x) | source: {src}")
    _log(f"n_genes : min {n_genes.min()} median {int(np.median(n_genes))} max {n_genes.max()}")

    if args.dry_run:
        _log("dry run: nothing written")
        return 0

    if args.backup:
        shutil.copy2(args.adata, args.adata + ".bak-predepth")
        _log(f"backup: {args.adata}.bak-predepth")
    with h5py.File(args.adata, "r+") as f:
        if n_counts is not None:
            _write_obs_column(f, "n_counts", n_counts)
        _write_obs_column(f, "n_genes", n_genes)
        _write_uns_provenance(f, prov)
    _log(f"h5ad updated: {args.adata}")

    if args.geojson:
        vals = {b: ({"n_counts": float(n_counts[i])} if n_counts is not None else {}) | {"n_genes": int(n_genes[i])}
                for i, b in enumerate(bc)}
        _patch_geojson(args.geojson, vals, args.backup, args.dry_run)
    else:
        _log("no --geojson given: the columns reach the API but not the map attributes")
    return 0


if __name__ == "__main__":
    sys.exit(main())
