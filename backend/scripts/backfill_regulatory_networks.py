#!/usr/bin/env python3
"""
Record which regulatory network each score family of an already-built dataset used, for the
frontend's network badge (Regulatory Activity (RNA) tab).

The pipeline writes this itself since 2026-12-20 (merge_outputs.py --grn-type/--sponge-network ->
uns["regulatory_networks"] -> meta["regulatory_networks"] in hexagons.geojson). Datasets built
before that show "network not recorded" until this script has patched them.

What is written (only for the score families the dataset actually has):
  tf_enrichment  AUCell/GSVA/ssGSEA/VIPER on the samplesheet GRN (any *_genie3 score)
  tf_ulm         decoupleR ULM: the samplesheet GRN, or CollecTRI when there was none (meta tf_names).
                 A ULM table with the TF complexes AP1 / NFKB was computed on CollecTRI (GENIE3/GRNBoost2
                 regulators are single genes), so check meta tf_names when unsure.
  cerna          SPONGE ceRNA modules (any *_sponge score)
each as {"name", "origin" (inferred / prior / cohort), "signed"} -- "signed" describes the
network's edges, not the scoring method.

The tool reads meta from hexagons.geojson, so that file is what gets patched (a copy with suffix
.bak_regnet is kept unless --no-backup). --adata also stores the same dict in the AnnData's uns,
so a later geojson rebuild (visium_to_geojson.py) keeps it; that rewrites the whole file.

Example (builtin BRCA Visium, GENIE3 GRN and SPONGE network):
    python3 backend/scripts/backfill_regulatory_networks.py \\
        --geojson backend/data/brca_visium/hexagons.geojson --grn-type genie3 --grn-origin cohort \\
        --grn-name "GENIE3 (TCGA-BRCA)" --ulm-network collectri --sponge-network --sponge-name "SPONGE (TCGA-BRCA)"
"""

import argparse
import json
import shutil
import sys
from pathlib import Path

GRN_TYPE_NETWORKS = {
    "genie3": {"name": "GENIE3", "origin": "inferred", "signed": False},
    "omnipath": {"name": "OmniPath", "origin": "prior", "signed": True},
}
COLLECTRI_NETWORK = {"name": "CollecTRI", "origin": "prior", "signed": True}
SPONGE_NETWORK = {"name": "SPONGE", "origin": "cohort", "signed": False}


def describe(meta: dict, grn_type: str, ulm_network: str | None, has_sponge: bool,
             grn_origin: str | None = None, grn_name: str | None = None, sponge_name: str | None = None) -> dict:
    score_names = [str(n) for n in meta.get("grn_score_names") or []]
    grn = dict(GRN_TYPE_NETWORKS[grn_type]) if grn_type != "none" else None
    if grn and grn_origin:
        grn["origin"] = grn_origin
    if grn and grn_name:
        grn["name"] = grn_name
    networks: dict = {}
    if grn and any(n.endswith("_genie3") for n in score_names):
        networks["tf_enrichment"] = dict(grn)
    if meta.get("tf_names"):
        if ulm_network == "collectri" or (ulm_network is None and grn is None):
            networks["tf_ulm"] = dict(COLLECTRI_NETWORK)
        elif ulm_network in GRN_TYPE_NETWORKS:
            networks["tf_ulm"] = dict(GRN_TYPE_NETWORKS[ulm_network])
        else:
            networks["tf_ulm"] = dict(grn)
    if has_sponge and any(n.endswith("_sponge") for n in score_names):
        networks["cerna"] = dict(SPONGE_NETWORK, **({"name": sponge_name} if sponge_name else {}))
    return networks


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--geojson", type=Path, required=True, help="the dataset's hexagons.geojson")
    parser.add_argument("--grn-type", required=True, choices=["genie3", "omnipath", "none"],
                        help="GRN the AUCell/GSVA/ssGSEA/VIPER scores were computed on (none: no GRN)")
    parser.add_argument("--ulm-network", choices=["genie3", "omnipath", "collectri"], default=None,
                        help="network of the ULM TF activity, if it differs from --grn-type "
                             "(e.g. a backfill_liana_scores.py run without --grn used CollecTRI)")
    parser.add_argument("--grn-origin", choices=["inferred", "sample", "cohort", "prior"], default=None,
                        help="where the GRN was learned: sample (this dataset), cohort (e.g. TCGA), "
                             "inferred (unknown); default from --grn-type")
    parser.add_argument("--grn-name", default=None,
                        help='name shown in the badge, e.g. "GENIE3 (TCGA-BRCA)" or "GRNBoost2"')
    parser.add_argument("--sponge-network", action="store_true", help="the dataset has SPONGE ceRNA scores")
    parser.add_argument("--sponge-name", default=None, help='name shown for the ceRNA network, e.g. "SPONGE (TCGA-BRCA)"')
    parser.add_argument("--adata", type=Path, default=None, help="also store the dict in this AnnData's uns")
    parser.add_argument("--no-backup", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()

    data = json.loads(args.geojson.read_text())
    meta = data.setdefault("meta", {})
    networks = describe(meta, args.grn_type, args.ulm_network, args.sponge_network, args.grn_origin, args.grn_name, args.sponge_name)
    print(json.dumps(networks, indent=2))
    if not networks:
        print("no regulatory score family found in meta, nothing to write", file=sys.stderr)
        return 1
    if args.dry_run:
        return 0

    if not args.no_backup:
        shutil.copy2(args.geojson, args.geojson.with_name(args.geojson.name + ".bak_regnet"))
    meta["regulatory_networks"] = networks
    args.geojson.write_text(json.dumps(data, separators=(",", ":")))
    print(f"wrote meta['regulatory_networks'] to {args.geojson}")

    if args.adata:
        import anndata as ad

        adata = ad.read_h5ad(args.adata)
        adata.uns["regulatory_networks"] = networks
        if not args.no_backup:
            shutil.copy2(args.adata, args.adata.with_name(args.adata.name + ".bak_regnet"))
        adata.write_h5ad(args.adata)
        print(f"wrote uns['regulatory_networks'] to {args.adata}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
