#!/usr/bin/env python3
"""
Merge swarm_nextflow score files (.pkl / .csv / .json, as the pipeline's processes write them)
into an already-served AnnData, exactly as the pipeline's MERGE_OUTPUTS step would.

Why this exists
---------------
When a pipeline step is added later (e.g. the ligand-receptor part of LIANA bivariate on the
measured stage, `LIANA_BIVARIATE_LR`, since 2026-12-21), datasets made before it can get its
tables without a full rerun: run the step's script by hand (`swarm_nextflow/bin/...`), then
merge its output files here. This imports `merge_score_outputs` from the pipeline's own
`bin/merge_outputs.py`, so file names map to the same obsm / uns keys (wide LIANA tables as
arrays with their names in uns['liana_columns'], float32), and nothing else in the h5ad changes.

With `--autocorr`, the Moran's I / Geary's C of the new tables are computed as the pipeline's
SPATIAL_AUTOCORRELATION step does (its `compute_spatial_autocorrelation`, analytic p-values,
FDR-BH), on the score files only: the expression tables in uns are left as they are. They are
stored under the same uns names as in a pipeline run (`<file stem>_moranI` / `_gearyC`).
With `--config`, the dataset config's `keys.obsm` / `keys.autocorrelation` (tool name -> pipeline
key) are rebuilt from the h5ad with the pipeline's own functions, so the tool finds the new tables.

Afterwards add the new entries to the GeoJSON with `patch_geojson_liana.py`.

Example
-------
    python3 backend/scripts/merge_pipeline_scores.py --pipeline-bin <swarm_nextflow>/bin \\
        --adata backend/data/gbm_at10_4a_dissociated/at10_4a_dissociated_swarm_tool.h5ad \\
        --scores lr/at10_4a_dissociated_ligand_receptor_*.pkl --autocorr moran geary \
        --config backend/data/gbm_at10_4a_dissociated/job_at10_4a_dissociated_config.json --backup
"""

import argparse
import json
import logging
import os
import shutil
import sys
from pathlib import Path

import anndata as ad


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--pipeline-bin", required=True, type=Path, help="swarm_nextflow/bin (for merge_outputs.py)")
    parser.add_argument("--adata", required=True, type=Path)
    parser.add_argument("--scores", required=True, type=Path, nargs="+")
    parser.add_argument("--autocorr", nargs="*", choices=["moran", "geary"], default=None,
                        help="Also compute Moran's I / Geary's C of the score files (pipeline settings)")
    parser.add_argument("--config", type=Path, default=None,
                        help="job_<sample>_<stage>_config.json to update (keys.obsm, keys.autocorrelation)")
    parser.add_argument("--out", type=Path, default=None, help="Defaults to updating --adata in place")
    parser.add_argument("--backup", action="store_true", help="Copy the input to <name>.pre-merge.h5ad first")
    args = parser.parse_args()

    sys.path.insert(0, str(args.pipeline_bin.resolve()))
    from merge_outputs import merge_score_outputs  # noqa: E402  (pipeline code)

    adata = ad.read_h5ad(args.adata)
    merged = merge_score_outputs(adata, args.scores)
    print(f"[merge-pipeline-scores] merged {len(merged)} of {len(args.scores)} files: {[p.name for p in merged]}")

    if args.autocorr:
        import pandas as pd
        from spatial_autocorrelation import compute_spatial_autocorrelation  # noqa: E402  (pipeline code)

        scores = {}
        for path in args.scores:
            if path.suffix.lower() not in (".pkl", ".pickle"):
                continue
            table = pd.read_pickle(path)
            if isinstance(table, pd.DataFrame):
                scores[path.stem] = table
        logging.basicConfig(level=logging.INFO, format="[spatial-autocorrelation] %(message)s")
        # On a copy: the pipeline function also writes the expression tables (uns moranI / gearyC), which stay as they are
        results = compute_spatial_autocorrelation(scores, adata.copy(), logging.getLogger("autocorr"), args.autocorr)
        results = {k: v for k, v in results.items() if not k.startswith("expr_")}
        adata.uns.update(results)
        print(f"[merge-pipeline-scores] autocorrelation tables: {sorted(results)}")

    if args.config:
        from swarm_tool_meta import TOOL_OBSM_ALIASES, autocorrelation_key_map  # noqa: E402  (pipeline code)

        config = json.loads(args.config.read_text())
        keys = config.setdefault("keys", {})
        keys["obsm"] = {tool: pipe for tool, pipe in TOOL_OBSM_ALIASES.items() if pipe in adata.obsm}
        keys["autocorrelation"] = autocorrelation_key_map(adata)
        if args.backup:
            backup = args.config.with_name(args.config.name + ".pre-merge")
            if not backup.exists():
                shutil.copy2(args.config, backup)
        args.config.write_text(json.dumps(config, indent=2))
        print(f"[merge-pipeline-scores] config keys updated: {args.config}")
    out = args.out or args.adata
    if args.backup and out == args.adata:
        backup = args.adata.with_name(args.adata.stem + ".pre-merge.h5ad")
        if not backup.exists():
            shutil.copy2(args.adata, backup)
            print(f"[merge-pipeline-scores] backup: {backup}")
    tmp = out.with_name(out.stem + ".tmp.h5ad")
    adata.write_h5ad(tmp, compression="lzf")  # as the pipeline writes the tool h5ad
    os.replace(tmp, out)
    print(f"[merge-pipeline-scores] written {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
