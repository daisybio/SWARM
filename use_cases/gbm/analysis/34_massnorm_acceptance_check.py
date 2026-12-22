#!/usr/bin/env python
"""[34: check of the mass-normalised projection on heart section heart_d8_ra, extends 32_mapping_mass_check.py from genes to score families]
Compares the OLD mapped object (Tangram project_genes, raw sum) with the NEW mass-normalised one (03_job_data/heart_d8_ra_massnorm_20261128/massnorm)
and with the measured (dissociated) ST object. mass = colSums(M), M = <sample>_mapping.h5ad (true mass, not a proxy).
Per object: (a) genes: median |Pearson corr(gene, mass)| and median Moran I (same 1500-gene sample/seed as script 32; measured = log1p CP10k if X are counts);
(b) per score family (AUCell, ssGSEA, VIPER, GSVA, ULM(CollecTRI x cell comp), PROGENy(MLM), ChromVAR): median |Spearman(score, mass)| over the features, share |rho|>0.3, median Moran I over features
for old / new mapped and, where the pipeline computed it, for the dissociated (measured) object. Graph: 6 nearest spatial neighbours, row-standardised (as 32).
Run inside a container with the pandas/numpy that wrote the pickled inputs (liana_anndata_mudata image). Usage: 34_massnorm_acceptance_check.py > results/34_massnorm_acceptance_heart_d8_ra.log"""
import glob, os, sys, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
from scipy.spatial import cKDTree
from scipy.stats import rankdata

W = "/path/to/nextflow_work"
B = "/path/to/swarm_data/03_job_data/heart_d8_ra_massnorm_20261128/massnorm/work"
S = "heart_d8_ra"
def one(pat):
    m = glob.glob(pat); assert len(m) == 1, (pat, m); return m[0]
OLD_MAPPED = one(f"{W}/c2/ecb51c*/{S}_mapped.h5ad"); MAPPING = one(f"{W}/c2/ecb51c*/{S}_mapping.h5ad")
NEW_MAPPED = f"{B}/MASSNORM/{S}_mapped.h5ad"; DISS = one(f"{W}/8e/c4dab9*/{S}_dissociated_clustered.h5ad")
OLD = {"AUCell": one(f"{W}/fe/7f6b4a*/{S}_mapped_aucell_scores.csv"), "ssGSEA": one(f"{W}/9c/9e98e6*/{S}_mapped_ssgsea_scores.csv"), "VIPER": one(f"{W}/19/02adc8*/{S}_mapped_viper_scores.csv"),
       "GSVA": one(f"{W}/35/a202fc*/{S}_mapped_gsva_scores.csv"), "ULM (CollecTRI x cell comp)": one(f"{W}/53/ee6cc0*/{S}_cell_comp_tf_activity_score_ulm.pkl"),
       "PROGENy (MLM)": one(f"{W}/06/42e34e*/{S}_pathway_activity_score_mlm.pkl"), "ChromVAR (sum, as run Nov-06)": one(f"{W}/b6/acd89e*/{S}_chromvar_spot_scores.csv")}
NEW = {"AUCell": f"{B}/AUCELL/{S}_mapped_aucell_scores.csv", "ssGSEA": f"{B}/SSGSEA/{S}_mapped_ssgsea_scores.csv", "VIPER": f"{B}/VIPER/{S}_mapped_viper_scores.csv", "GSVA": f"{B}/GSVA/{S}_mapped_gsva_scores.csv",
       "ULM (CollecTRI x cell comp)": f"{B}/LIANA_BIV/{S}_cell_comp_tf_activity_score_ulm.pkl", "PROGENy (MLM)": f"{B}/LIANA_UNSUP/{S}_pathway_activity_score_mlm.pkl",
       "ChromVAR (sum, as run Nov-06)": f"{B}/SPATIAL_PROJECTION/{S}_chromvar_spot_scores.csv"}
DIS = {"AUCell": one(f"{W}/48/534c26*/{S}_dissociated_aucell_scores.csv"), "ssGSEA": one(f"{W}/43/917cbf*/{S}_dissociated_ssgsea_scores.csv"), "VIPER": one(f"{W}/15/0a0c75*/{S}_dissociated_viper_scores.csv"),
       "GSVA": one(f"{W}/60/9703f3*/{S}_dissociated_gsva_scores.csv")}
NEW["ChromVAR (mass-normalised)"] = NEW.pop("ChromVAR (sum, as run Nov-06)"); OLD["ChromVAR (raw sum)"] = OLD.pop("ChromVAR (sum, as run Nov-06)")
NEW = {k.replace("ChromVAR (mass-normalised)", "ChromVAR"): v for k, v in NEW.items()}; OLD = {k.replace("ChromVAR (raw sum)", "ChromVAR"): v for k, v in OLD.items()}


def load(path):
    if path.endswith(".pkl"):
        d = pd.read_pickle(path)
        if isinstance(d, dict): d = next(iter(d.values()))
        return pd.DataFrame(d)          # spots x features
    d = pd.read_csv(path, index_col=0)
    return d if "chromvar" in path else d.T      # score csvs are features x spots; chromvar csv is spots x motifs


M = ad.read_h5ad(MAPPING); Mx = M.X.toarray() if sp.issparse(M.X) else np.asarray(M.X)
mass_all = pd.Series(Mx.sum(0), index=M.var_names)
old = ad.read_h5ad(OLD_MAPPED); new = ad.read_h5ad(NEW_MAPPED); ds = ad.read_h5ad(DISS)
spots = [s for s in old.obs_names if s in set(ds.obs_names) and s in set(new.obs_names)]; n = len(spots)
mass = mass_all.reindex(spots).values; xy = np.asarray(ds.obsm["spatial"], float)[ds.obs_names.get_indexer(spots)]
nn = cKDTree(xy).query(xy, k=7)[1][:, 1:]; Wm = sp.csr_matrix((np.full(n * 6, 1 / 6), (np.repeat(np.arange(n), 6), nn.ravel())), shape=(n, n))
def moran(Z):
    Z = np.asarray(Z, float); Z = Z - np.nanmean(Z, 0); den = (Z * Z).sum(0)
    with np.errstate(all="ignore"): return np.asarray((Z * (Wm @ Z)).sum(0) / den).ravel()
print(f"== heart_d8_ra acceptance check: {n} shared spots; mass (colSums M): median {np.median(mass):.3f}, CV {mass.std() / mass.mean():.3f}; Moran I of mass {moran(mass[:, None])[0]:.3f}")
print(f"old mapped {OLD_MAPPED}\nnew mapped {NEW_MAPPED}\nmeasured   {DISS}\n")

# (a) genes, same sampling as script 32
rng = np.random.default_rng(0); NG = 1500
names_o = [str(g).upper() for g in old.var_names]; names_n = [str(g).upper() for g in new.var_names]; names_d = [str(g).upper() for g in ds.var_names]
common = sorted(set(names_o) & set(names_n) & set(names_d)); g = np.sort(rng.choice(len(common), min(NG, len(common)), replace=False)); sel = [common[i] for i in g]
def cols(a, names, obs_names):
    idx = {x: i for i, x in enumerate(names)}; gi = np.array([idx[x] for x in sel]); o = np.argsort(gi); X = a.X[:, gi[o]]; X = X.toarray() if sp.issparse(X) else np.asarray(X)
    out = np.zeros((a.n_obs, len(gi)), np.float32); out[:, o] = X; return out[a.obs_names.get_indexer(obs_names)]
Xo, Xn, Xd = cols(old, names_o, spots), cols(new, names_n, spots), cols(ds, names_d, spots)
if np.allclose(Xd, np.round(Xd)):
    lib = np.asarray(ds.obs["total_counts"])[ds.obs_names.get_indexer(spots)] if "total_counts" in ds.obs else Xd.sum(1); Xd = np.log1p(Xd / np.maximum(lib, 1)[:, None] * 1e4); print("measured X: counts -> log1p CP10k")
keep = (Xo.std(0) > 0) & (Xn.std(0) > 0) & (Xd.std(0) > 0); Xo, Xn, Xd = Xo[:, keep], Xn[:, keep], Xd[:, keep]; print(f"genes tested: {Xo.shape[1]}")
def gcorr(X): return np.array([np.corrcoef(X[:, j], mass)[0, 1] for j in range(X.shape[1])])
for lab, X in [("OLD mapped (raw sum)", Xo), ("NEW mapped (mass-normalised)", Xn), ("measured", Xd)]:
    r = gcorr(X); print(f"GENES {lab:30s}: median |corr(gene, mass)| {np.nanmedian(np.abs(r)):.3f} | share |r|>0.5 {np.nanmean(np.abs(r) > 0.5):.3f} | median Moran I {np.nanmedian(moran(X)):.3f} | share I>0.2 {np.nanmean(moran(X) > 0.2):.3f}")
print()

# (b) score families
def fam_stats(df):
    df = df.reindex(spots); df = df.loc[:, df.notna().all() & (df.std() > 0)]
    if df.shape[1] == 0: return None
    R = np.apply_along_axis(rankdata, 0, df.values); rm = rankdata(mass); rho = np.array([np.corrcoef(R[:, j], rm)[0, 1] for j in range(R.shape[1])])
    return df.shape[1], np.median(np.abs(rho)), np.mean(np.abs(rho) > 0.3), np.median(rho), np.nanmedian(moran(df.values))
print("family | object | n features | median |Spearman(score, mass)| | share |rho|>0.3 | median signed rho | median Moran I")
for fam in OLD:
    for lab, path in [("old mapped", OLD[fam]), ("NEW mapped", NEW.get(fam)), ("measured", DIS.get(fam))]:
        if path is None: print(f"{fam} | {lab} | not computed by the pipeline for the measured object"); continue
        if not os.path.exists(path): print(f"{fam} | {lab} | MISSING {path}"); continue
        try:
            st = fam_stats(load(path))
            print(f"{fam} | {lab} | " + ("no usable features" if st is None else f"n={st[0]} | {st[1]:.3f} | {st[2]:.3f} | {st[3]:+.3f} | Moran {st[4]:.3f}"))
        except Exception as e: print(f"{fam} | {lab} | ERROR {type(e).__name__}: {e}")
