#!/usr/bin/env python
"""Tangram parameter experiment for at10_4a (cells mode, same inputs/genes as the pipeline run): which settings give a less diffuse, more accurate nucleus -> spot mapping?
Pipeline baseline = tg.map_cells_to_space(..., mode='cells') with ALL upstream defaults (lambda_g1=1, lambda_g2=0, lambda_d=0, lambda_r=0, 1000 epochs, lr 0.1, unseeded).
Variants (name -> kwargs) below. A fixed 10% of the training genes is HELD OUT of the fit; per variant we report: cosine(pred, measured) per gene on spots for train genes, held-out genes and 500 random non-training genes,
mapping diffuseness (effective spots per nucleus = exp(entropy), median max weight), and spot-wise agreement of the Tangram cell-type composition (M^T x type one-hot) with cell2location coarse composition.
Saves M (nuclei x spots, float16) + metrics.json under /path/to/swarm_data/03_job_data/gbm_tangram_variants/at10_4a/<variant>/.
Run inside the tangram image (slurm/25_tangram_variants.sbatch, array over variants). Uses the pipeline's resolved inputs from the Nextflow work dir."""
import sys, os, json, time, numpy as np, pandas as pd, scanpy as sc, anndata as ad, torch, tangram as tg
pd.options.future.infer_string = False
sys.path.append("/path/to/pylibs/libpysal")   # libpysal 4.12.1 (pip --no-deps --target): missing from the tangram image, needed by the 2025 refinement terms
VARIANTS = {"v0_default_seed1": dict(random_state=1), "v0_default_seed2": dict(random_state=2), "v1_g2": dict(lambda_g2=1, random_state=1),
            "v2_r1e-6": dict(lambda_r=1e-6, random_state=1), "v3_r1e-5": dict(lambda_r=1e-5, random_state=1), "v4_r1e-4": dict(lambda_r=1e-4, random_state=1), "v5_g2_r1e-5": dict(lambda_g2=1, lambda_r=1e-5, random_state=1),
            # round 2: 2025 refinements + density prior, all on top of lambda_g2=1 (geary omitted: its n_spots^2 x n_genes tensor needs ~50 GB)
            "w1_g2_nbr0.5": dict(lambda_g2=1, lambda_neighborhood_g1=0.5, random_state=1), "w2_g2_nbr2": dict(lambda_g2=1, lambda_neighborhood_g1=2, random_state=1),
            "w3_g2_isl1": dict(lambda_g2=1, lambda_ct_islands=1, random_state=1), "w4_g2_isl10": dict(lambda_g2=1, lambda_ct_islands=10, random_state=1),
            "w5_g2_moran1": dict(lambda_g2=1, lambda_moran=1, random_state=1), "w6_g2_getis1": dict(lambda_g2=1, lambda_getis_ord=1, random_state=1),
            "w7_g2_uniform": dict(lambda_g2=1, density_prior="uniform", random_state=1), "w8_g2_nbr1_isl1": dict(lambda_g2=1, lambda_neighborhood_g1=1, lambda_ct_islands=1, random_state=1),
            "w9_g2_seed2": dict(lambda_g2=1, random_state=2),
            # round 3: daisybio Tangram_Refinement_Strategies 'combi' settings for Visium (scripts/visium_mouse_cortex_training.py) vs the original objective, 5 seeds each for their consistency metrics
            **{f"c{k}_combi_seed{k}": dict(learning_rate=0.72, lambda_g1=0.99, lambda_neighborhood_g1=0.96, lambda_ct_islands=0.17, lambda_getis_ord=0.71, lambda_r=2.95e-9, lambda_l2=1e-18, random_state=k) for k in range(1, 6)},
            **{f"o{k}_orig_seed{k}": dict(random_state=k) for k in (3, 4, 5)},
            }
name = sys.argv[1]; kw = VARIANTS[name]; EVAL_ONLY = len(sys.argv) > 2 and sys.argv[2] == "eval"; torch.set_num_threads(int(os.environ.get("OMP_NUM_THREADS", 8)))
W = "/path/to/nextflow_work/"; B = W + "64/e5e40b48760e496290e3c8185a32e5/"; D = "/path/to/swarm_data"
OUT = f"{D}/03_job_data/gbm_tangram_variants/at10_4a/{name}"; os.makedirs(OUT, exist_ok=True); t0 = time.time()
ad_sc = sc.read_h5ad(B + "at10_4a_resolved.h5ad"); ad_st = sc.read_h5ad(B + "at10_4a_st_resolved.h5ad"); genes = list(dict.fromkeys([l.strip() for l in open(B + "at10_4a_selected_genes.txt") if l.strip()] + list(ad_sc.uns.get("selected_genes", []))))
ad_sc.var_names = ad_sc.var["symbol"].astype(str).values; ad_st.var_names = ad_st.var["symbol"].astype(str).values
for a in (ad_sc, ad_st): a.var_names_make_unique(); a.obs_names_make_unique()
rng = np.random.default_rng(123)                                                   # fixed split, identical for all variants
low = lambda xs: [str(x).lower() for x in xs]
common = sorted(set(low(ad_sc.var_names)) & set(low(ad_st.var_names))); gl = [g for g in dict.fromkeys(low(genes)) if g in set(common)]
hold = set(rng.choice(gl, size=len(gl) // 10, replace=False)); train = [g for g in gl if g not in hold]
others = [g for g in common if g not in set(gl)]; other_eval = list(rng.choice(others, size=min(500, len(others)), replace=False))
print(name, kw, f"| genes selected {len(gl)} train {len(train)} held-out {len(hold)} other-eval {len(other_eval)}", flush=True)
tg.pp_adatas(ad_sc, ad_st, genes=train)
if EVAL_ONLY:                                                                      # reuse a saved fit (fp16 M) -> evaluation only
    M = np.load(f"{OUT}/M_float16.npy").astype(np.float32); nuc_names = [l.strip() for l in open(f"{OUT}/nuclei.csv")]; spot_names = [l.strip() for l in open(f"{OUT}/spots.csv")]
else:
    ad_map = tg.map_cells_to_space(ad_sc, ad_st, mode="cells", device="cpu", cluster_label="annotation_coarse", **kw)
    M = np.asarray(ad_map.X, np.float32); nuc_names = list(ad_map.obs_names); spot_names = list(ad_map.var_names); print("fit done", round(time.time() - t0), "s; M", M.shape, flush=True)
    np.save(f"{OUT}/M_float16.npy", M.astype(np.float16)); pd.Series(nuc_names).to_csv(f"{OUT}/nuclei.csv", index=False, header=False); pd.Series(spot_names).to_csv(f"{OUT}/spots.csv", index=False, header=False)
assert list(ad_sc.obs_names) == nuc_names and list(ad_st.obs_names) == spot_names
ad_sc.var_names = low(ad_sc.var_names); ad_st.var_names = low(ad_st.var_names)
Xs = ad_sc.X.toarray() if hasattr(ad_sc.X, "toarray") else np.asarray(ad_sc.X); gix = {g: i for i, g in enumerate(ad_sc.var_names)}; six = {g: i for i, g in enumerate(ad_st.var_names)}
Xt = ad_st.X.toarray() if hasattr(ad_st.X, "toarray") else np.asarray(ad_st.X)
def cosg(gs):
    gs = [g for g in gs if g in gix and g in six]; P = M.T @ Xs[:, [gix[g] for g in gs]]; T = Xt[:, [six[g] for g in gs]].astype(np.float64); return (P * T).sum(0) / (np.sqrt((P.astype(np.float64) ** 2).sum(0) * (T ** 2).sum(0)) + 1e-12)       # P = M^T X_sc = tg.project_genes
res = dict(name=name, kwargs=kw, n_train=len(train), n_hold=len(hold))
for lab, gs in [("train", train), ("heldout", sorted(hold)), ("other", other_eval)]:
    c = cosg(gs); res[f"cos_{lab}_mean"] = float(np.nanmean(c)); res[f"cos_{lab}_median"] = float(np.nanmedian(c)); res[f"n_eval_{lab}"] = int(len(c))
ent = -(np.where(M > 0, M * np.log(np.where(M > 0, M, 1)), 0)).sum(1); res["eff_spots_per_nucleus_mean"] = float(np.exp(ent).mean()); res["median_max_weight"] = float(np.median(M.max(1)))
ct = ad_sc.obs.loc[nuc_names, "annotation_coarse"].astype(str).values; types = sorted(set(ct)); oh = np.stack([(ct == t).astype(np.float32) for t in types], 1); comp = M.T @ oh          # spots x types
live = ad.read_h5ad(f"{D}/04_live/data/gbm_at10_4a_dissociated/at10_4a_dissociated_swarm_tool.h5ad", backed="r"); C = live.obsm["c2l_coarse_abundance"]; C = C.drop(columns=["unmapped"], errors="ignore")
comp = pd.DataFrame(comp, index=spot_names, columns=types).reindex(C.index); cor = {}
for t in types:
    if t in C.columns and comp[t].std() > 0: cor[t] = float(np.corrcoef(comp[t].values, C[t].values)[0, 1])
res["composition_corr_vs_c2l"] = cor; res["composition_corr_mean"] = float(np.mean(list(cor.values()))); res["runtime_s"] = round(time.time() - t0); res["eval_only"] = EVAL_ONLY
json.dump(res, open(f"{OUT}/metrics.json", "w"), indent=1); print(json.dumps(res, indent=1))
