"""Merge the standalone SPONGE-branch tables into copies of the at10_4a tool objects -> test bundle.
Per stage (dissociated, mapped), bundle = <out>/bundle/at10_4a_<stage>/ :
  h5ad copy + obsm aucell_scores_sponge, spongeffects_GSVA_scores_sponge, spongeffects_ssGSEA_scores_sponge (spots x modules; table is modules x spots -> transposed, aligned to obs_names, as bin/merge_outputs.py)
  extra/subnets/*_subnets_sponge.parquet, extra/modules/*_sponge_modules.json ; the existing extra/* (GRN subnets, modules, dgea, networks), hexagons.geojson, multiome/ are symlinked from the combi run
  job_at10_4a_<stage>_config.json = the run's config with output_files.sponge_subnets_path / sponge_genesets_path set (relative, like the genie ones)
Not done (pipeline does it, not needed to show the tab): Moran's I / Geary's C of the new score tables (keys.autocorrelation).
Gene ids: the SPONGE network/modules use Ensembl ids; everything written to the bundle (obsm columns, module keys and members, subnet geneA/geneB) is translated to the dataset's gene symbols
(var ensembl_id -> var symbol; for Ensembl ids that occur twice in var or are not in var at all, the SPONGEdb symbol). The Ensembl-named originals stay in <out>/<stage>/. The complete-network parquet (not read by the tool) stays untranslated.
usage: 107_patch_sponge_tcga_into_h5ad.py   Log: results/107_patch_sponge_tcga_into_h5ad.log"""
import os, json, shutil
import anndata as ad, pandas as pd

D = "/path/to/swarm_data/03_job_data"; R = f"{D}/gbm_at10_4a_combi/results/swarm_outputs"; T = f"{D}/gbm_sponge_tcga_test"
KEYS = {"aucell": "aucell_scores_sponge", "gsva": "spongeffects_GSVA_scores_sponge", "ssgsea": "spongeffects_ssGSEA_scores_sponge"}
for st in ("dissociated", "mapped"):
    ds = f"at10_4a_{st}"; src = f"{R}/{ds}"; b = f"{T}/bundle/{ds}"
    os.makedirs(f"{b}/extra/subnets", exist_ok=True); os.makedirs(f"{b}/extra/modules", exist_ok=True)
    a = ad.read_h5ad(f"{src}/{ds}_swarm_tool.h5ad")
    ev = a.var["ensembl_id"].astype(str); sy = a.var["symbol"].astype(str)
    dup = ev.duplicated(keep=False)
    m2s = dict(zip(ev[~dup], sy[~dup]))
    db = pd.read_csv("/path/to/swarm_data/01_raw_data/human_brain_glioblastoma/spongedb_lgg_idhwt/sponge_ds79.csv.gz", usecols=["g1_ensg", "g1", "g2_ensg", "g2"])
    dbs = dict(zip(db.g1_ensg, db.g1)); dbs.update(zip(db.g2_ensg, db.g2))
    for e in ev[dup].unique(): m2s[e] = dbs.get(e, sy[ev == e].iloc[0])
    tr = lambda x: m2s.get(x, dbs.get(x, x)); print(st, "ensembl ids in var:", len(m2s), "| duplicated ids resolved via SPONGEdb:", ev[dup].nunique(), flush=True)
    for m, key in KEYS.items():
        t = pd.read_csv(f"{T}/{st}/{ds}_{m}_sponge_scores.csv", index_col=0); t.index = [tr(x) for x in t.index]; assert t.index.is_unique; t = t.T
        t.index = t.index.astype(str); miss = a.obs_names.difference(t.index); assert len(miss) == 0, (m, len(miss))
        a.obsm[key] = t.reindex(a.obs_names); print(st, key, a.obsm[key].shape, flush=True)
    a.write_h5ad(f"{b}/{ds}_swarm_tool.h5ad"); del a
    sub = pd.read_parquet(f"{T}/{st}/{ds}_subnets_sponge.parquet"); n0 = len(sub)
    for c in ("geneA", "geneB"): sub[c] = sub[c].map(tr)
    sub.to_parquet(f"{b}/extra/subnets/{ds}_subnets_sponge.parquet", index=False)
    mod = json.load(open(f"{T}/{st}/{ds}_sponge_modules.json"))
    mod = {tr(k): list(dict.fromkeys(tr(g) for g in v)) for k, v in mod.items()}
    json.dump(mod, open(f"{b}/extra/modules/{ds}_sponge_modules.json", "w"))
    print(st, "subnet edges", n0, "| ids left untranslated:", int(sub.geneA.str.startswith("ENSG").sum() + sub.geneB.str.startswith("ENSG").sum()), "| modules", len(mod), flush=True)
    for sub in ("subnets", "modules", "dgea", "networks"):  # existing extras: link each file
        if os.path.isdir(f"{src}/extra/{sub}"):
            os.makedirs(f"{b}/extra/{sub}", exist_ok=True)
            for f in os.listdir(f"{src}/extra/{sub}"):
                if not os.path.exists(f"{b}/extra/{sub}/{f}"): os.symlink(f"{src}/extra/{sub}/{f}", f"{b}/extra/{sub}/{f}")
    for f in ("hexagons.geojson", "multiome"):
        if os.path.exists(f"{src}/{f}") and not os.path.exists(f"{b}/{f}"): os.symlink(f"{src}/{f}", f"{b}/{f}")
    c = json.load(open(f"{src}/job_{ds}_config.json"))
    c["output_files"]["sponge_subnets_path"] = f"extra/subnets/{ds}_subnets_sponge.parquet"
    c["output_files"]["sponge_genesets_path"] = f"extra/modules/{ds}_sponge_modules.json"
    json.dump(c, open(f"{b}/job_{ds}_config.json", "w"), indent=2); print("bundle", b)
