#!/usr/bin/env python3
"""
Build a servable SWARM dataset folder for one GSE213688 (Wu et al. 2021 / 2023) Visium section from its raw GEO files.

Why this exists
---------------
Only section M2 of the TNBC series is a built-in dataset (a cellxgene object processed by the pipeline). The other
annotated sections (M5, M8, M11, ...) exist as raw GEO downloads. This script makes them openable in the tool with what
can be derived from those files alone:

  X                                    CP10k + log1p of the filtered count matrix (same convention as the served objects)
  obsm['spatial']                      (x, y) = (pxl_col, pxl_row) of tissue_positions_list
  obs['pathologist_annotation']        the authors' annotation (spots without one stay NaN)
  obs['n_counts'], obs['n_genes']      raw UMI total and detected genes (sequencing depth covariates)
  var['ensembl_id']                    from the matrix; with --cellxgene-h5ad also var['feature_type'] (gene biotype), for SPONGE
  obsm['pathway_activity_score_mlm']   PROGENy (backend/data/progeny_model_human.csv), decoupler `mlm`, as in the pipeline
  obsm['pathway_activity_padj_mlm']    its adjusted p-values
  with --cellxgene-h5ad:               the authors' Stereoscope deconvolution (see below)
  obsm['X_pca'], ['X_umap'], obs['leiden'] come from backfill_squidpy_scores.py (next step, see below)

Stereoscope: the GEO files carry no deconvolution. It is in the section's CELLxGENE dataset (collection bfd55632-15e2-4dde-a1b9-02ade511fc4d,
title = the GSM + section name, e.g. GSM6592052_M5; the same source as the built-in M2). With --cellxgene-h5ad the eight scores
(B-cells, CAFs, Cancer Epithelial, Endothelial, Myeloid, Normal Epithelial, PVL, T-cells), `stereoscope_annotation` (top type) and
`cell_type` are copied by barcode, as obs columns and as obsm['celltype_scores'] like the built-in M2.

This script alone does not add Tangram cell-type scores, ligand-receptor and TF layers, or GRN scores; the backfill steps
below add all of these except Tangram.

Run (from backend/; decoupler >= 2 is needed, e.g. `pip install --target <dir> decoupler marsilea adjustText` and PYTHONPATH):

    python3 scripts/build_geo_visium_section.py --raw-dir <dir with the three GEO files> --stem GSM6592052_M5 \\
        --out data/brca_visium_m5 --title "BRCA TNBC section M5 (GSM6592052)"
    python3 scripts/backfill_squidpy_scores.py --adata data/brca_visium_m5/adata.h5ad          (leiden, UMAP, Moran's I)
    python3 scripts/backfill_liana_scores.py --adata data/brca_visium_m5/adata.h5ad --cell-comp-key celltype_scores \
        --skip pathway_activity --organism human                  (ligand-receptor, CollecTRI TF activity, cell-comp x TF; needs liana + decoupler, OmniPath online)
    python3 scripts/backfill_regulatory_autocorr.py --adata data/brca_visium_m5/adata.h5ad \
        --keys pathway_activity_score_mlm celltype_scores tf_activity_score_ulm ligand_receptor_cosine_similarity \
               ligand_receptor_NMF_factors cell_comp_tf_activity_cosine_similarity
    python3 scripts/backfill_regulatory_scores.py --adata data/brca_visium_m5/adata.h5ad \
        --genie3-network data/networks_brca/genie3_BRCA_mrn.csv --description st --n-cores 4 --keep-work-dir
        (Regulatory Scores tab: AUCell / GSVA / ssGSEA / VIPER on the top-100k-edge GENIE3 regulons, as in the pipeline.
         Needs `Rscript` with AUCell, GSVA, viper, SPONGE, doMC, data.table, dplyr, jsonlite, optparse, tibble, Matrix on PATH
         (on Apple silicon: a conda env created with CONDA_SUBDIR=osx-64, since bioconductor-biobase has no arm64 build), and a
         `python3` on PATH that can import decoupler and liana for the merge step (checked before R starts). About 1-3.5 h per
         section under Rosetta; the regulon build and GSVA dominate.)
    python3 scripts/backfill_regulatory_scores.py --adata data/brca_visium_m5/adata.h5ad \
        --sponge-network data/networks_brca/sponge_network_smaller.csv \
        --sponge-analysis data/networks_brca/breast_invasive_carcinoma_networkAnalysis.csv --description st --n-cores 4 --keep-work-dir
        (SPONGE ceRNA modules: AUCell / GSVA / ssGSEA. Needs var['ensembl_id'] and var['feature_type'], i.e. a build with
         --cellxgene-h5ad. sponge_network_smaller.csv is M2's brca_visium/sponge_network_smaller.parquet as CSV: every edge of the
         full TCGA-BRCA interaction network with p.adj <= 0.05, which contains every edge the --mscor 0.1 --padj 0.05 filter keeps.)
    After each run: convert the *_network_filtered_st.csv the backfill writes next to the adata to .parquet and name it in
    config.json (output_files.genie_network_path / sponge_network_path; once converted below, in the job_..._config.json).
    python3 visium_to_geojson.py --adata data/brca_visium_m5/adata.h5ad --outpath data/brca_visium_m5/hexagons.geojson
    python3 scripts/backfill_dgea_grouping.py --adata ... --geojson data/brca_visium_m5/hexagons.geojson --column cell_type
    python3 scripts/backfill_dgea_grouping.py --adata ... --geojson ... --column pathologist_annotation   (AFTER the geojson: regenerating it drops meta.dgea)
    python3 scripts/to_pipeline_layout.py data/brca_visium_m5
        (last: config.json becomes the pipeline's job_brca_visium_m5_dissociated_config.json, so the folder has the format
         of a swarm_nextflow result folder: a built-in dataset in data/, and the same folder can be uploaded)

Not done here: Tangram projection; the ATAC / Multiome tabs need multiome data, which these sections do not have.

The backend registers the folder as builtin_<folder name> on the next start (listed in DEFAULT_DATASETS in main.py, it is
ticked in the dataset dialog and loaded with the registry off).
"""
import argparse
import json
import pathlib

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

BACKEND = pathlib.Path(__file__).resolve().parents[1]


def read_counts(h5_path: pathlib.Path):
    f = h5py.File(h5_path, "r")["matrix"]
    shape = tuple(f["shape"][:])
    X = sp.csc_matrix((f["data"][:], f["indices"][:], f["indptr"][:]), shape=shape).T.tocsr()
    barcodes = np.asarray([b.decode() for b in f["barcodes"][:]], dtype=object)
    symbols = np.asarray([b.decode() for b in f["features"]["name"][:]], dtype=object)
    return X, barcodes, symbols


def gene_annotation(h5_path: pathlib.Path, cellxgene_h5ad: pathlib.Path | None) -> pd.DataFrame:
    """Per gene, in the order of the 10x matrix: `ensembl_id` (from the matrix) and, with a CELLxGENE h5ad,
    `feature_type` = its gene biotype (lncRNA, protein_coding, ...; empty where CELLxGENE lacks the gene).
    SPONGE (backfill_regulatory_scores.py) needs both: its modules are keyed by Ensembl id and seeded from
    lncRNA / protein_coding genes."""
    ids = np.asarray([b.decode() for b in h5py.File(h5_path, "r")["matrix"]["features"]["id"][:]], dtype=object)
    out = pd.DataFrame({"ensembl_id": ids.astype(str)})
    if cellxgene_h5ad is not None:
        biotype = ad.read_h5ad(cellxgene_h5ad, backed="r").var["feature_type"].astype(str)
        out["feature_type"] = pd.Series(ids).map(biotype).fillna("").astype(str).values
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw-dir", required=True, type=pathlib.Path)
    ap.add_argument("--stem", required=True, help="file prefix, e.g. GSM6592052_M5")
    ap.add_argument("--out", required=True, type=pathlib.Path, help="dataset folder (created)")
    ap.add_argument("--title", default=None)
    ap.add_argument("--alias", default=None, help="name in the dataset selector (default: the title)")
    ap.add_argument("--cellxgene-h5ad", type=pathlib.Path, default=None,
                    help="the section's CELLxGENE h5ad: adds the Stereoscope scores and annotation")
    ap.add_argument("--progeny", type=pathlib.Path, default=BACKEND / "data" / "progeny_model_human.csv")
    args = ap.parse_args()

    import decoupler as dc  # imported late so --help works without it

    X, bc, sym = read_counts(args.raw_dir / f"{args.stem}_filtered_feature_bc_matrix.h5")
    pos = pd.read_csv(args.raw_dir / f"{args.stem}_tissue_positions_list.csv.gz", header=None, index_col=0)
    ann = pd.read_csv(args.raw_dir / f"{args.stem}_pathologist_annotations.csv.gz", index_col=0).iloc[:, 0]

    n_counts = np.asarray(X.sum(1)).ravel().astype(float)
    n_genes = np.asarray((X > 0).sum(1)).ravel().astype(np.int64)
    Xn = sp.diags(1e4 / np.maximum(n_counts, 1)) @ X
    Xn.data = np.log1p(Xn.data)

    obs = pd.DataFrame(index=pd.Index(bc.astype(str)))
    obs["pathologist_annotation"] = pd.Categorical(ann.reindex(bc).values)
    obs["n_counts"] = n_counts
    obs["n_genes"] = n_genes
    A = ad.AnnData(Xn.tocsr().astype(np.float32), obs=obs, var=pd.DataFrame(index=pd.Index(sym.astype(str))))
    A.var_names_make_unique()
    A.var["feature_name"] = A.var_names.astype(str)
    for col, values in gene_annotation(args.raw_dir / f"{args.stem}_filtered_feature_bc_matrix.h5", args.cellxgene_h5ad).items():
        A.var[col] = values.values
    A.obsm["spatial"] = pos.loc[bc, [5, 4]].values.astype(float)

    net = pd.read_csv(args.progeny)[["source", "target", "weight"]]
    dc.mt.mlm(data=A, net=net, verbose=False, raw=False)
    score = A.obsm.pop("score_mlm")
    padj = A.obsm.pop("padj_mlm")
    A.obsm["pathway_activity_score_mlm"] = score if isinstance(score, pd.DataFrame) else pd.DataFrame(score, index=A.obs_names)
    A.obsm["pathway_activity_padj_mlm"] = padj if isinstance(padj, pd.DataFrame) else pd.DataFrame(padj, index=A.obs_names)

    if args.cellxgene_h5ad is not None:
        ST = ["B-cells", "CAFs", "Cancer Epithelial", "Endothelial", "Myeloid", "Normal Epithelial", "PVL", "T-cells"]
        cx = ad.read_h5ad(args.cellxgene_h5ad).obs
        missing = [c for c in ST + ["stereoscope_annotation", "cell_type"] if c not in cx.columns]
        if missing:
            raise SystemExit(f"{args.cellxgene_h5ad} lacks {missing}")
        cx = cx.reindex(A.obs_names)
        scores = cx[ST].apply(pd.to_numeric).astype(float)
        if scores.isna().any(axis=None):
            raise SystemExit("Stereoscope scores missing for some spots of this section; barcodes do not match?")
        for c in ST:
            A.obs[c] = scores[c].values
        A.obs["stereoscope_annotation"] = pd.Categorical(cx["stereoscope_annotation"].astype(str).values)
        A.obs["cell_type"] = pd.Categorical(cx["cell_type"].astype(str).values)
        A.obsm["celltype_scores"] = scores.copy()

    title = args.title or args.stem
    A.uns["title"] = title
    A.uns["citation"] = (
        "Wu et al., Lab Invest 2023, https://doi.org/10.1016/j.labinv.2023.100258 (GEO GSE213688). Built from the raw GEO files by "
        "backend/scripts/build_geo_visium_section.py: CP10k + log1p, PROGENy (decoupler mlm)"
        + ("; Stereoscope scores and annotation from the CELLxGENE dataset of the section." if args.cellxgene_h5ad else "; no cell-type deconvolution."))
    A.uns["depth_columns_provenance"] = {
        "n_counts": "total UMI per spot of the GEO filtered_feature_bc_matrix.h5",
        "n_genes": "genes with at least one UMI in the spot, same matrix",
    }

    args.out.mkdir(parents=True, exist_ok=True)
    A.write_h5ad(args.out / "adata.h5ad")
    (args.out / "config.json").write_text(json.dumps({
        "dataset": "Visium",
        "alias": args.alias or title,
        "description": f"{title}; raw GEO files, PROGENy" + (", Stereoscope from CELLxGENE" if args.cellxgene_h5ad else " only (no cell-type deconvolution)"),
        "organism": "human",
        "output_files": {"adata_path": "adata.h5ad"},
    }, indent=2) + "\n")
    print(f"{args.stem}: {A.n_obs} spots, {A.n_vars} genes, {int(A.obs['pathologist_annotation'].notna().sum())} annotated "
          f"-> {args.out / 'adata.h5ad'}")
    print(A.obs["pathologist_annotation"].value_counts(dropna=False).to_string())


if __name__ == "__main__":
    main()
