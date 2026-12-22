#!/usr/bin/env python
"""46b: Tangram density-prior / constrained-mode variants for at10_4a. Same inputs, held-out genes (rng 123), seed 1, preset 'default' and cos/eff-spot metrics as 25_tangram_variants.py (stock = v0_default_seed1, whose saved fit is reused as baseline);
the new options are passed through the same code path as the pipeline (load_density_prior from SWARM-Nextflow/bin/tangram_mapping.py).
Saves M (float16, nuclei x spots), F_out (constrained) and metrics.json under 03_job_data/gbm_tangram_density_tests/<variant>/. Metrics for constrained runs use only nuclei with filter > 0.5 (as the pipeline projects them).
Run in the tangram image: python 46b_tangram_map.py (array over variants)."""
import sys, os, json, time, importlib.util, numpy as np, pandas as pd, scanpy as sc, torch, tangram as tg
pd.options.future.infer_string = False
RES = "/path/to/SWARM/use_cases/gbm/analysis/results"; NREF = 12050
spec = importlib.util.spec_from_file_location("tm", "/path/to/SWARM-Nextflow/bin/tangram_mapping.py"); tm = importlib.util.module_from_spec(spec); spec.loader.exec_module(tm)
VARIANTS = {"d1_prior_ld10": dict(mode="cells", prior="rna_count_based", kw=dict(lambda_d=10, random_state=1)),
            "d2_prior_ld100": dict(mode="cells", prior="rna_count_based", kw=dict(lambda_d=100, random_state=1)),
            "d3_c2l_ld10": dict(mode="cells", prior=f"{RES}/46b_c2l_total_counts_at10_4a.csv", kw=dict(lambda_d=10, random_state=1)),
            "c1_constr80_ld10": dict(mode="constrained", prior="rna_count_based", kw=dict(lambda_d=10, target_count=round(0.8 * NREF), random_state=1)),
            "c2_constr50_ld10": dict(mode="constrained", prior="rna_count_based", kw=dict(lambda_d=10, target_count=round(0.5 * NREF), random_state=1))}
name = sys.argv[1]; V = VARIANTS[name]; torch.set_num_threads(int(os.environ.get("OMP_NUM_THREADS", 4)))
W = "/path/to/nextflow_work/"; B = W + "64/e5e40b48760e496290e3c8185a32e5/"; D = "/path/to/swarm_data"
OUT = f"{D}/03_job_data/gbm_tangram_density_tests/{name}"; os.makedirs(OUT, exist_ok=True); t0 = time.time()
ad_sc = sc.read_h5ad(B + "at10_4a_resolved.h5ad"); ad_st = sc.read_h5ad(B + "at10_4a_st_resolved.h5ad"); genes = list(dict.fromkeys([l.strip() for l in open(B + "at10_4a_selected_genes.txt") if l.strip()] + list(ad_sc.uns.get("selected_genes", []))))
assert ad_sc.n_obs == NREF
ad_sc.var_names = ad_sc.var["symbol"].astype(str).values; ad_st.var_names = ad_st.var["symbol"].astype(str).values
for a in (ad_sc, ad_st): a.var_names_make_unique(); a.obs_names_make_unique()
rng = np.random.default_rng(123); low = lambda xs: [str(x).lower() for x in xs]
common = sorted(set(low(ad_sc.var_names)) & set(low(ad_st.var_names))); gl = [g for g in dict.fromkeys(low(genes)) if g in set(common)]
hold = set(rng.choice(gl, size=len(gl) // 10, replace=False)); train = [g for g in gl if g not in hold]
others = [g for g in common if g not in set(gl)]; other_eval = list(rng.choice(others, size=min(500, len(others)), replace=False))
print(name, V, f"| genes selected {len(gl)} train {len(train)} held-out {len(hold)} other-eval {len(other_eval)}", flush=True)
tg.pp_adatas(ad_sc, ad_st, genes=train)
kw = dict(V["kw"])
if V["prior"] in tm.KEYWORD_PRIORS: kw["density_prior"] = V["prior"]
else: ad_st.obs["rna_count_based_density"] = tm.load_density_prior(V["prior"], list(ad_st.obs_names)); kw["density_prior"] = "rna_count_based"
ad_map = tg.map_cells_to_space(ad_sc, ad_st, mode=V["mode"], device="cpu", cluster_label="annotation_coarse", **kw)
M = np.asarray(ad_map.X, np.float32); nuc_names = list(ad_map.obs_names); spot_names = list(ad_map.var_names); print("fit done", round(time.time() - t0), "s; M", M.shape, flush=True)
F = ad_map.obs["F_out"].values.astype(np.float32) if "F_out" in ad_map.obs else np.ones(len(M), np.float32)
np.save(f"{OUT}/M_float16.npy", M.astype(np.float16)); np.save(f"{OUT}/F_out.npy", F)
pd.Series(nuc_names).to_csv(f"{OUT}/nuclei.csv", index=False, header=False); pd.Series(spot_names).to_csv(f"{OUT}/spots.csv", index=False, header=False)
assert list(ad_sc.obs_names) == nuc_names and list(ad_st.obs_names) == spot_names
keep = F > 0.5; M = M[keep]
ad_sc.var_names = low(ad_sc.var_names); ad_st.var_names = low(ad_st.var_names)
Xs = ad_sc.X.toarray() if hasattr(ad_sc.X, "toarray") else np.asarray(ad_sc.X); Xs = Xs[keep]; gix = {g: i for i, g in enumerate(ad_sc.var_names)}; six = {g: i for i, g in enumerate(ad_st.var_names)}
Xt = ad_st.X.toarray() if hasattr(ad_st.X, "toarray") else np.asarray(ad_st.X)
def cosg(gs):
    gs = [g for g in gs if g in gix and g in six]; P = M.T @ Xs[:, [gix[g] for g in gs]]; T = Xt[:, [six[g] for g in gs]].astype(np.float64); return (P * T).sum(0) / (np.sqrt((P.astype(np.float64) ** 2).sum(0) * (T ** 2).sum(0)) + 1e-12)
res = dict(name=name, mode=V["mode"], prior=V["prior"], kwargs=V["kw"], n_train=len(train), n_hold=len(hold), n_kept=int(keep.sum()))
for lab, gs in [("train", train), ("heldout", sorted(hold)), ("other", other_eval)]:
    c = cosg(gs); res[f"cos_{lab}_mean"] = float(np.nanmean(c)); res[f"cos_{lab}_median"] = float(np.nanmedian(c)); res[f"n_eval_{lab}"] = int(len(c))
Mn = M / np.maximum(M.sum(1, keepdims=True), 1e-12)   # rows already sum to 1 (softmax)
ent = -(np.where(M > 0, M * np.log(np.where(M > 0, M, 1)), 0)).sum(1); res["eff_spots_per_nucleus_mean"] = float(np.exp(ent).mean()); res["median_max_weight"] = float(np.median(M.max(1)))
res["runtime_s"] = round(time.time() - t0); json.dump(res, open(f"{OUT}/metrics.json", "w"), indent=1); print(json.dumps(res, indent=1))
