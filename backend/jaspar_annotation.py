"""TF / JASPAR_family / JASPAR_class for motif tables (chromVAR Moran/Geary, differential motif activity). The same function lives in the
pipeline as swarm_nextflow/bin/swarm_tool_meta.py::add_jaspar_columns (keep both identical; tests: swarm_nextflow/tests/python/
test_add_jaspar_columns.py). Used by visium_to_geojson.py and scripts/jaspar/patch_motif_tables_jaspar_all.py."""
import logging
import os
from pathlib import Path

import pandas as pd

LOGGER = logging.getLogger(__name__)

# JASPAR 2024 CORE (Homo sapiens) class / family per motif id (backend/resources/, made by backend/scripts/jaspar/make_jaspar_annotation.sh). Env JASPAR_ANNOTATION overrides the path; env SWARM_ORGANISM / --organism sets the species.
JASPAR_ANNOTATION = Path(os.environ.get("JASPAR_ANNOTATION") or Path(__file__).resolve().parent / "resources" / "jaspar2024_core_hsapiens_annotation.tsv")
JASPAR_UNANNOTATED = "not in JASPAR 2024 human CORE"  # visible flag (never a silent empty cell) for motifs the annotation does not know
HUMAN_NAMES = {"homo sapiens", "human", "hsapiens", "h. sapiens", "9606", "hs", ""}
_ANN_CACHE: dict = {}


def _blank(v) -> bool:
    return v is None or (isinstance(v, float) and v != v) or str(v).strip().lower() in ("", "nan", "none")


def _load_annotation():
    """(by_id, by_base, by_name) dicts of {key: (tf_name, class, family)}; None if the file is missing. Cached per path."""
    if JASPAR_ANNOTATION in _ANN_CACHE:
        return _ANN_CACHE[JASPAR_ANNOTATION]
    res = None
    if JASPAR_ANNOTATION.is_file():
        ann = pd.read_csv(JASPAR_ANNOTATION, sep="\t", dtype=str).fillna("")
        by_id, by_base, by_name = {}, {}, {}
        for r in ann.itertuples(index=False):
            val = (r.tf_name, r.jaspar_class, r.jaspar_family)
            mid = r.motif_id.strip().upper(); base, _, ver = mid.partition(".")
            by_id[mid] = val
            if base not in by_base or int(ver or 0) > by_base[base][0]:  # other JASPAR release / version of the same matrix: newest known
                by_base[base] = (int(ver or 0), val)
            by_name.setdefault(r.tf_name.strip().upper(), val)
        res = (by_id, {k: v[1] for k, v in by_base.items()}, by_name)
    _ANN_CACHE[JASPAR_ANNOTATION] = res
    return res


def add_jaspar_columns(table: pd.DataFrame, motif_tf: dict | None = None, organism: str | None = None) -> pd.DataFrame:
    """Make sure a motif table (chromVAR Moran/Geary or differential motif activity) has TF, JASPAR_family and JASPAR_class, in that
    order right after the motif id column (`motif_id`, else `motif`, else the index). Idempotent: existing non-empty cells are kept,
    empty cells are filled.
    - id match: exact (case/space-insensitive, e.g. MA0081.3), else the same matrix in another version/JASPAR release (MA0081.2 ->
      newest known MA0081.x), else the id read as a TF name ('FOS::JUN', case-insensitive).
    - TF: existing value, else `motif_tf` (the pipeline's motif -> TF mapping), else the annotation's name.
    - a motif the annotation does not know stays visible: JASPAR_family/_class = JASPAR_UNANNOTATED (never silently empty).
    - organism other than human: the annotation is human CORE only; matching is still tried (JASPAR matrix ids are species-
      independent) but a warning with the number of unannotated motifs is logged; never raises.
    - annotation file missing: warning; TF is still filled, JASPAR columns are skipped."""
    if not isinstance(table, pd.DataFrame) or table.empty:
        return table
    organism = organism if organism is not None else os.environ.get("SWARM_ORGANISM", "")
    id_col = next((c for c in ("motif_id", "motif") if c in table.columns), None)
    ids = table[id_col] if id_col else pd.Series(table.index, index=table.index)
    keys = [str(i).strip().upper() for i in ids]
    ann = _load_annotation()
    motif_tf = {str(k).strip().upper(): v for k, v in (motif_tf or {}).items()}
    hit = []
    for k in keys:
        a = None
        if ann:
            a = ann[0].get(k) or ann[1].get(k.partition(".")[0]) or ann[2].get(k)
        hit.append(a)
    out = table.copy()
    # TF
    tf_old = out["TF"].tolist() if "TF" in out.columns else [None] * len(out)
    tf_new = [t if not _blank(t) else (motif_tf.get(k) if not _blank(motif_tf.get(k)) else (a[0] if a else ""))
              for t, k, a in zip(tf_old, keys, hit)]
    if "TF" in out.columns:
        out["TF"] = tf_new
    else:
        out.insert(out.columns.get_loc(id_col) + 1 if id_col else len(out.columns), "TF", tf_new)
    if ann is None:
        LOGGER.warning("JASPAR annotation %s not found: JASPAR_family/JASPAR_class columns not added", JASPAR_ANNOTATION)
        return out
    pos = out.columns.get_loc("TF") + 1
    for k, (col, j) in enumerate([("JASPAR_family", 2), ("JASPAR_class", 1)]):
        old = out[col].tolist() if col in out.columns else [None] * len(out)
        new = [o if not _blank(o) else (a[j] if a and a[j] else JASPAR_UNANNOTATED) for o, a in zip(old, hit)]
        if col in out.columns:
            out[col] = new
        else:
            out.insert(pos + k, col, new)
    miss = sum(a is None for a in hit)
    if miss:
        human = str(organism).strip().lower() in HUMAN_NAMES
        LOGGER.warning("JASPAR: %d of %d motifs not in the JASPAR 2024 human CORE annotation%s; flagged as '%s'", miss, len(hit),
                       "" if human else f" (organism '{organism}': the annotation is human only, species-specific matrices stay unannotated)",
                       JASPAR_UNANNOTATED)
    return out
