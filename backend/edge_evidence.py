"""
Per-edge evidence for one TF (Regulatory Activity (RNA) > Edge Evidence).

One row per TF -> target edge, from two sources:
  * the RNA network the TF activity scores used (GENIE3 / GRNBoost2 / ... weights), and
  * the multiome GRN evaluation (edge_evidence.csv written by swarm_nextflow's network_assembly.R
    or patched in with bin/patch_edge_evidence.R), when the dataset has one.

Evidence layers (numbers as in the edge-test list):
  1  prior            target in the evaluation's prior GRN (ATAC runs only)
  2  co-expression    RNA network weight and rank among the TF's targets
  3  regulon activity TF-level: mean score and Moran's I of the TF's activity
  4  spatial          TF-target Pearson r over spots and bivariate Moran's I (same W as Spatial Correlation)
  5  peak-gene links  linked peaks, promoter / distal
  6  passing peaks    linked peaks that pass the peak filters
  7  motif present    motif occurrences, proximal / distal / promoter
  8  motif enriched   enrichment log2FC and adjusted p
  9  footprint        local footprint score, background mean, adjusted p
  10 promoter         motif in the promoter
  11 de novo          not in the prior GRN, proposed from motifs
  12 chromVAR, 13 differential motif activity, 14 global footprint, 15 TF expression: TF-level
Grades (green / yellow / red / blue / gray) are the GRN evaluation's, from layers 5-9.
"""

from __future__ import annotations

import json
import math
import os
import re
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

import spatial_correlation as sc_corr
from grn_utils import GrnEvaluationUtils

MAX_RNA_TARGETS = 300

_CACHE: Dict[Tuple[str, float], Any] = {}
_W_CACHE: Dict[int, Any] = {}

ATAC_COLUMNS = [
    "grade", "prior", "de_novo", "regulation",
    "linked_peaks_promoter", "linked_peaks_distal", "passing_peaks_promoter", "passing_peaks_distal",
    "motif", "n_motifs", "proximal_motif_count", "distal_motif_count", "promoter_motif_count", "in_promoter",
    "log2fc_proximal", "padj_proximal", "log2fc_distal", "padj_distal",
    "footprint_score", "footprint_bg_mean", "footprint_padj", "footprints_used",
]


def _cached(path: Path, loader):
    key = (str(path), os.path.getmtime(path))
    if key not in _CACHE:
        for old in [k for k in _CACHE if k[0] == str(path)]:
            _CACHE.pop(old, None)
        _CACHE[key] = loader(path)
    return _CACHE[key]


def _clean(value: Any) -> Any:
    """JSON-safe scalar: NaN / inf -> None, numpy -> python."""
    if value is None:
        return None
    if isinstance(value, (np.bool_, bool)):
        return bool(value)
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (float, np.floating)):
        f = float(value)
        return f if math.isfinite(f) else None
    if isinstance(value, str) and value.upper() in ("NA", "NAN", ""):
        return None
    return value


def _safe_name(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", str(value))


# ----------------------------------------------------------------------------- dataset files

def dataset_config(job_dir: Path) -> Dict[str, Any]:
    """The dataset's tool config (config.json or the pipeline's job_*_config.json), {} if none."""
    candidates = [job_dir / "config.json"] + sorted(job_dir.glob("job_*_config.json"))
    for path in candidates:
        if path.exists():
            try:
                return _cached(path, lambda p: json.loads(p.read_text()))
            except Exception:
                return {}
    return {}


def _output_file(job_dir: Path, config: Dict[str, Any], key: str) -> Optional[Path]:
    value = (config.get("output_files") or {}).get(key)
    if not value or not isinstance(value, str):
        return None
    path = Path(value)
    path = path if path.is_absolute() else job_dir / path
    return path if path.exists() else None


def _output_files(job_dir: Path, config: Dict[str, Any], key: str) -> List[Tuple[str, Path]]:
    """(name, path) for an output_files entry that is a dict, list or single path."""
    value = (config.get("output_files") or {}).get(key)
    items: List[Tuple[str, str]] = []
    if isinstance(value, dict):
        items = [(str(k), str(v)) for k, v in value.items() if v]
    elif isinstance(value, list):
        items = [(Path(str(v)).stem, str(v)) for v in value if v]
    elif isinstance(value, str):
        items = [(Path(value).stem, value)]
    out = []
    for name, raw in items:
        path = Path(raw) if Path(raw).is_absolute() else job_dir / raw
        if path.exists():
            out.append((name, path))
    return out


def _read_network(path: Path) -> pd.DataFrame:
    df = pd.read_parquet(path) if path.suffix == ".parquet" else pd.read_csv(path)
    cols = {c.lower(): c for c in df.columns}
    src = cols.get("regulatorygene") or cols.get("source") or cols.get("tf") or df.columns[0]
    tgt = cols.get("targetgene") or cols.get("target") or df.columns[1]
    wgt = cols.get("weight") or cols.get("importance") or (df.columns[2] if df.shape[1] > 2 else None)
    out = pd.DataFrame({"tf": df[src].astype(str), "target": df[tgt].astype(str)})
    out["weight"] = pd.to_numeric(df[wgt], errors="coerce") if wgt is not None else np.nan
    return out


def rna_network(job_dir: Path, config: Dict[str, Any], dataset: Dict[str, Any]) -> Tuple[Optional[pd.DataFrame], Optional[str]]:
    """The TF network with weights: the complete one if the dataset ships it, else the filtered one."""
    path = _output_file(job_dir, config, "grn_network_full_path")
    if path is None and (job_dir / "grn_network_full.parquet").exists():
        path = job_dir / "grn_network_full.parquet"
    if path is None:
        # Pipeline results keep the complete input network in extra/networks/ without naming it in the config
        found = sorted((job_dir / "extra" / "networks").glob("*_network_full_gene.parquet"))
        path = found[0] if found else None
    if path is None:
        raw = dataset.get("genie_network_path") or (config.get("output_files") or {}).get("genie_network_path")
        if raw:
            p = Path(raw) if Path(raw).is_absolute() else job_dir / raw
            path = p if p.exists() else None
    if path is None:
        return None, None
    return _cached(path, _read_network), path.name


def motif_mapping(job_dir: Path, config: Dict[str, Any]) -> Dict[str, List[str]]:
    """TF -> motif ids (JASPAR names split at '::', '(var.x)' removed, as network_assembly.R does)."""
    path = _output_file(job_dir, config, "motif_to_tf_csv_path")
    if path is None:
        return {}

    def load(p: Path) -> Dict[str, List[str]]:
        df = pd.read_csv(p)
        id_col = next((c for c in ("motif_id", "Motif_ID", "motif") if c in df.columns), df.columns[0])
        tf_col = next((c for c in ("TF", "TF_Name", "tf") if c in df.columns), df.columns[1])
        out: Dict[str, List[str]] = {}
        for motif, name in zip(df[id_col].astype(str), df[tf_col].astype(str)):
            for tf in re.sub(r"\(var\..*\)", "", name).split("::"):
                out.setdefault(tf.strip().upper(), []).append(motif)
        return out

    return _cached(path, load)


# ----------------------------------------------------------------------------- GRN evaluation runs

def _run_go_part(run: str) -> str:
    parts = run.split("__", 2)
    return parts[2] if len(parts) == 3 else run


def _run_context(run: str) -> str:
    parts = run.split("__", 2)
    return "__".join(parts[:2]) if len(parts) == 3 else run


def evaluation_runs(job_dir: Path) -> Dict[str, Path]:
    """GRN evaluation run name -> its edge_evidence.csv (runs without one are left out)."""
    out = {}
    for run in GrnEvaluationUtils.list_available_runs(job_dir):
        path = GrnEvaluationUtils.get_grn_evaluation_path(job_dir, run, source="both")
        if path and (path / "edge_evidence.csv").exists():
            out[run] = path / "edge_evidence.csv"
    return out


def _read_evidence(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, low_memory=False)
    df["TF"] = df["TF"].astype(str)
    df["gene"] = df["gene"].astype(str)
    df["_go_safe"] = df["go_id"].astype(str).map(_safe_name)
    return df


def _context_evidence(runs: Dict[str, Path], run: str) -> pd.DataFrame:
    """The context's evidence table, read once per context (each run folder holds the same copy)."""
    context = _run_context(run)
    first = next(r for r in sorted(runs) if _run_context(r) == context)
    return _cached(runs[first], _read_evidence)


def runs_for_tf(runs: Dict[str, Path], tf: str) -> List[Dict[str, Any]]:
    """Runs whose network has edges from `tf`, with the edge count."""
    out = []
    tf_u = tf.upper()
    for run in sorted(runs):
        df = _context_evidence(runs, run)
        sel = df[(df["_go_safe"] == _run_go_part(run)) & (df["TF"].str.upper() == tf_u)]
        if len(sel):
            out.append({"run": run, "context": _run_context(run), "go_id": str(sel["go_id"].iloc[0]),
                        "edges": int(len(sel)),
                        "grades": {k: int(v) for k, v in sel["grade"].value_counts().items()}})
    return out


def _default_run(options: List[Dict[str, Any]], tf: str) -> Optional[str]:
    if not options:
        return None
    own = [o for o in options if o["go_id"].upper().endswith(":" + tf.upper()) or _run_go_part(o["run"]).upper().endswith("_" + tf.upper())]
    pool = own or options
    return max(pool, key=lambda o: (o["grades"].get("green", 0), o["edges"]))["run"]


# ----------------------------------------------------------------------------- expression / spatial

def _weights(adata) -> Any:
    key = id(adata)
    if key not in _W_CACHE:
        _W_CACHE.clear()
        _W_CACHE[key] = sc_corr.build_spatial_weight_matrix(adata)
    return _W_CACHE[key]


def _gene_vector(adata, gene: str) -> Optional[np.ndarray]:
    try:
        found = sc_corr._find_gene(adata, gene)
    except Exception:
        return None
    if not found:
        return None
    _name, matrix, idx = found
    vec = sc_corr._extract_raw(matrix, idx)
    if vec.dtype.kind not in "fiub":
        return None
    return np.nan_to_num(vec.astype(np.float64), nan=0.0, posinf=0.0, neginf=0.0)


def _gene_vectors(adata, genes: List[str]) -> Dict[str, np.ndarray]:
    """Like _gene_vector for many genes, slicing each expression matrix once (a CSR column at a
    time is ~30 ms; 300 targets in one slice take a fraction of that)."""
    by_matrix: Dict[int, Tuple[Any, List[Tuple[str, int]]]] = {}
    for gene in genes:
        try:
            found = sc_corr._find_gene(adata, gene)
        except Exception:
            found = None
        if not found:
            continue
        _name, matrix, idx = found
        by_matrix.setdefault(id(matrix), (matrix, []))[1].append((gene, idx))
    out: Dict[str, np.ndarray] = {}
    for matrix, items in by_matrix.values():
        cols = [idx for _gene, idx in items]
        block = matrix[:, cols]
        block = block.toarray() if hasattr(block, "toarray") else np.asarray(block)
        block = np.nan_to_num(block.astype(np.float64), nan=0.0, posinf=0.0, neginf=0.0)
        for j, (gene, _idx) in enumerate(items):
            out[gene] = block[:, j]
    return out


def _pearson(x: np.ndarray, y: np.ndarray) -> Optional[float]:
    if np.std(x) == 0 or np.std(y) == 0:
        return None
    return float(np.corrcoef(x, y)[0, 1])


def _obsm_column(adata, key: str, column: str) -> Optional[np.ndarray]:
    table = adata.obsm.get(key) if hasattr(adata.obsm, "get") else None
    if table is None or not isinstance(table, pd.DataFrame):
        return None
    cols = {str(c).upper(): c for c in table.columns}
    col = cols.get(column.upper())
    if col is None:
        return None
    vec = pd.to_numeric(table[col], errors="coerce").to_numpy(dtype=np.float64)
    return np.nan_to_num(vec, nan=0.0)


# ----------------------------------------------------------------------------- TF-level layers

# (obsm key, label, network family of meta["regulatory_networks"])
ACTIVITY_KEYS = [
    ("aucell_scores_genie3", "AUCell", "tf_enrichment"),
    ("viper_scores_genie3", "VIPER", "tf_enrichment"),
    ("tf_activity_score_ulm", "ULM", "tf_ulm"),
]


def tf_layers(adata, job_dir: Path, config: Dict[str, Any], tf: str, W, tf_motifs: List[str]) -> List[Dict[str, Any]]:
    layers: List[Dict[str, Any]] = []

    expr = _gene_vector(adata, tf)
    if expr is not None:
        layers.append({
            "layer": 15, "label": "TF expression",
            "values": {"mean": _clean(expr.mean()), "pct_spots": _clean(100.0 * float((expr > 0).mean())),
                       "morans_i": _clean(sc_corr.compute_bivariate_morans_i(expr, expr, W))},
        })

    obsm_alias = ((config.get("keys") or {}).get("obsm") or {})
    for key, label, family in ACTIVITY_KEYS:
        vec = _obsm_column(adata, key, tf)
        if vec is None and key in obsm_alias:
            vec = _obsm_column(adata, obsm_alias[key], tf)
        if vec is not None:
            layers.append({
                "layer": 3, "label": f"Regulon activity ({label})", "network_family": family,
                "values": {"mean": _clean(vec.mean()), "morans_i": _clean(sc_corr.compute_bivariate_morans_i(vec, vec, W))},
            })

    if tf_motifs:
        chromvar_keys = [k for k in adata.obsm.keys() if "chromvar" in str(k).lower()]
        best = None
        for key in chromvar_keys:
            for motif in tf_motifs:
                vec = _obsm_column(adata, key, motif)
                if vec is None:
                    continue
                mi = sc_corr.compute_bivariate_morans_i(vec, vec, W)
                if best is None or mi > best[2]:
                    best = (motif, vec, mi)
        if best is not None:
            layers.append({"layer": 12, "label": "chromVAR deviation",
                           "values": {"motif": best[0], "mean": _clean(best[1].mean()), "morans_i": _clean(best[2])}})

        for name, path in _output_files(job_dir, config, "diff_motif_activity_csv_paths"):
            try:
                df = _cached(path, pd.read_csv)
            except Exception:
                continue
            if "motif" not in df.columns:
                continue
            sel = df[df["motif"].astype(str).isin(tf_motifs)]
            if len(sel):
                pcol = "p_val_adj" if "p_val_adj" in sel.columns else None
                row = sel.sort_values(pcol).iloc[0] if pcol else sel.iloc[0]
                layers.append({"layer": 13, "label": "Differential motif activity",
                               "values": {"comparison": name, "motif": str(row["motif"]),
                                          "avg_diff": _clean(row.get("avg_diff")), "padj": _clean(row.get("p_val_adj"))}})

        plots = [n for n, p in _output_files(job_dir, config, "footprint_pdf_paths")
                 if any(m in p.name for m in tf_motifs)]
        if plots:
            layers.append({"layer": 14, "label": "Global footprint", "values": {"plots": plots}})
    return layers


# ----------------------------------------------------------------------------- the table

def build_edge_evidence(adata, job_dir: Path, dataset: Dict[str, Any], tf: str, run: Optional[str] = None,
                        max_rna_targets: int = MAX_RNA_TARGETS) -> Dict[str, Any]:
    config = dataset_config(job_dir)
    network, network_file = rna_network(job_dir, config, dataset)
    runs = evaluation_runs(job_dir)
    run_options = runs_for_tf(runs, tf) if runs else []
    if run and run not in runs:
        run = None
    if run is None:
        run = _default_run(run_options, tf)
    tf_motifs = motif_mapping(job_dir, config).get(tf.upper(), [])

    rows: Dict[str, Dict[str, Any]] = {}

    if network is not None:
        sub = network[network["tf"].str.upper() == tf.upper()].sort_values("weight", ascending=False)
        n_targets = len(sub)
        for rank, (target, weight) in enumerate(zip(sub["target"], sub["weight"]), start=1):
            if rank > max_rna_targets:
                break
            rows[target] = {"target": target, "in_rna_network": True, "rna_weight": _clean(weight),
                            "rna_rank": rank, "rna_targets": n_targets}

    atac_rows = 0
    if run:
        df = _context_evidence(runs, run)
        sel = df[(df["_go_safe"] == _run_go_part(run)) & (df["TF"].str.upper() == tf.upper())]
        atac_rows = len(sel)
        for rec in sel.to_dict("records"):
            target = rec["gene"]
            row = rows.setdefault(target, {"target": target, "in_rna_network": False if network is not None else None,
                                           "rna_weight": None, "rna_rank": None})
            row["in_evaluation"] = True
            for col in ATAC_COLUMNS:
                row[col] = _clean(rec.get(col))

    W = _weights(adata)
    tf_vec = _gene_vector(adata, tf)
    vectors = _gene_vectors(adata, list(rows))
    for target, row in rows.items():
        vec = vectors.get(target)
        row["target_in_data"] = vec is not None
        if vec is None or tf_vec is None:
            row["pearson_r"] = None
            row["bivariate_morans_i"] = None
            continue
        row["pearson_r"] = _clean(_pearson(tf_vec, vec))
        row["bivariate_morans_i"] = _clean(sc_corr.compute_bivariate_morans_i(tf_vec, vec, W))
        row["target_mean_expr"] = _clean(vec.mean())

    grade_order = {"green": 0, "yellow": 1, "red": 2, "blue": 3, "black": 4, "gray": 5}
    ordered = sorted(rows.values(), key=lambda r: (
        grade_order.get(r.get("grade"), 6),
        -(r.get("rna_weight") or -1e9) if r.get("rna_weight") is not None else 1e9,
        r["target"],
    ))

    return {
        "tf": tf,
        "rna_network_file": network_file,
        "rna_network_available": network is not None,
        "tf_in_rna_network": bool(network is not None and (network["tf"].str.upper() == tf.upper()).any()),
        "tf_in_data": tf_vec is not None,
        "has_atac": bool(runs),
        "runs": run_options,
        "run": run,
        "atac_edges": atac_rows,
        "tf_motifs": tf_motifs,
        "tf_layers": tf_layers(adata, job_dir, config, tf, W, tf_motifs),
        "rows": ordered,
    }


def evidence_tf_options(adata, job_dir: Path, dataset: Dict[str, Any]) -> Dict[str, Any]:
    """TFs to pick from: regulators of the RNA network and TFs with evaluated edges."""
    config = dataset_config(job_dir)
    network, _ = rna_network(job_dir, config, dataset)
    tfs: Dict[str, Dict[str, Any]] = {}
    if network is not None:
        for tf, n in network.groupby("tf").size().items():
            tfs[tf] = {"tf": tf, "rna_targets": int(n), "evaluated_edges": 0}
    runs = evaluation_runs(job_dir)
    seen_contexts = set()
    for run in sorted(runs):
        ctx = _run_context(run)
        if ctx in seen_contexts:
            continue
        seen_contexts.add(ctx)
        df = _context_evidence(runs, run)
        for tf, n in df.groupby("TF").size().items():
            entry = tfs.setdefault(tf, {"tf": tf, "rna_targets": 0, "evaluated_edges": 0})
            entry["evaluated_edges"] += int(n)
    return {"has_atac": bool(runs), "tfs": sorted(tfs.values(), key=lambda e: e["tf"].upper())}
