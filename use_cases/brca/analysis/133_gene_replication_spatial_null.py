#!/usr/bin/env python
"""[133: does the gene-level M2 -> M5 replication of immune-stroma vs tumour (73: 62% of the top-100 M2 genes same sign and |z|>1.96 in M5, 31% over all genes) survive nulls that keep the spatial structure of the labels?]
Contrast, covariates, genes, normalisation exactly as 73 (immune stroma vs tumour, partial rank correlation r given [1, log10 nUMI] ('nuis') or plus the immune-marker score ('nuis_imm'); common genes M2/M5).
Statistic: fraction of the top-100 genes of one section (by |z| against its Moran surrogates, as 73) with the same sign and |z|>1.96 in the other section; reference = same fraction over all common genes.
Nulls (each judged against the OBSERVED other section, and the observed pair judged against each null):
 N1 Moran spectral surrogates of M5 (73's nulls, 3,000): M2 top-100 fixed, M5 r replaced by the surrogate r_s (z_s = r_s / sd of surrogates).
 N2 Moran surrogates of M2: top-100 re-selected from the surrogate z_s, validated against observed M5.
 N3 both sections surrogate (independent draws).
 N4 region shift: the M5 (and M2) annotated-spot label field (immune/tumour/fibrous) is rotated by a random angle and translated by a random vector (tissue geometry, patch sizes and contacts preserved); spots without a source spot within 1.5 pitches are dropped; r recomputed on the shifted immune/tumour spots with the global rank matrix (1,000 shifts); z = r / sd over shifts. Observed pair re-judged with this z too ('observed under N4 z').
Outputs: results/133_gene_replication_spatial_null.csv, .log. Run: python 133_gene_replication_spatial_null.py"""
import sys, time, numpy as np, pandas as pd, h5py, scipy.sparse as sp
from scipy.stats import rankdata
from scipy.spatial import cKDTree
sys.path.insert(0, "/path/to/SWARM/use_cases/heart_avn/analysis"); sys.path.insert(0, "/path/to/SWARM/use_cases/mtg/analysis")
from spatial_contrast import contrast; from common import read_obs
t0 = time.time(); log = lambda *a: print(f"[{time.time() - t0:5.0f}s]", *a, flush=True)
RAW = "/path/to/swarm_data/01_raw_data/human_breast_cancer"; NS, NSH = 3000, 1000; rng = np.random.default_rng(1)
SEC = {"M2": ("GSM6592049_M2", {"Tumor stroma fibrous": "fibrous", "Tumor stroma with inflammation": "immune", "Tumor cells": "tumour"}), "M5": ("GSM6592052_M5", {"Fibrosis": "fibrous", "High TILs Stroma": "immune", "Tumour Cells": "tumour"})}
IMM = "PTPRC CD3E CD8A CD74 MS4A1".split(); D = {}
for s, (fn, cmap) in SEC.items():
    f = h5py.File(f"{RAW}/{fn}.h5ad", "r"); o = read_obs(f, ["pathologist_annotation"]); v = f["var"]["feature_name"]; cats = np.asarray([x.decode() if isinstance(x, bytes) else x for x in v["categories"][:]], object); sym = np.asarray([str(x).split("_ENSG")[0] for x in cats[v["codes"][:]]], object)
    g = f["X"]; X = sp.csr_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=tuple(f["X"].attrs["shape"])); xy = f["obsm"]["spatial"][:].astype(float); pitch = float(np.median(cKDTree(xy).query(xy, k=2)[0][:, 1]))
    cls = o.pathologist_annotation.map(cmap).values; keep = np.where(pd.notna(cls))[0]; Xk = X[keep]; tot = np.asarray(Xk.sum(1)).ravel(); Xn = sp.diags(1e4 / np.maximum(tot, 1)) @ Xk; Xn.data = np.log1p(Xn.data)
    det = np.asarray((Xk > 0).mean(0)).ravel() >= 0.05; Xd = Xn.tocsc()[:, det].toarray().astype(np.float32); gn = sym[det]; _, first = np.unique(gn, return_index=True); kk = np.sort(first); Xd, gn = Xd[:, kk], list(gn[kk])
    Z = (Xd - Xd.mean(0)) / (Xd.std(0) + 1e-9); gi = {g_: i for i, g_ in enumerate(gn)}; imm = Z[:, [gi[g_] for g_ in IMM if g_ in gi]].mean(1)
    D[s] = dict(Z=Z, genes=gn, cls=cls[keep].astype(str), xy=xy[keep], nu=np.log10(tot + 1), pitch=pitch, imm=imm); log(s, len(keep), len(gn))
com = [g for g in D["M2"]["genes"] if g in set(D["M5"]["genes"])]
for s in D: ix = [D[s]["genes"].index(g) for g in com]; D[s]["Z"] = D[s]["Z"][:, ix]; D[s]["R"] = np.apply_along_axis(rankdata, 0, D[s]["Z"]).astype(np.float64)   # global ranks over all annotated spots (N4)
log("common genes", len(com))
def covs(d, u, ver): return np.column_stack([np.ones(len(u)), d["nu"][u]] + ([d["imm"][u]] if ver == "nuis_imm" else []))
def obs_and_moran(s, ver):
    d = D[s]; a = d["cls"]; im = np.where(a == "immune")[0]; tu = np.where(a == "tumour")[0]; u = np.r_[im, tu]; ind = np.r_[np.ones(len(im)), np.zeros(len(tu))]
    Rk = np.apply_along_axis(rankdata, 0, d["Z"][u]).astype(np.float64); return contrast(Rk, ind, covs(d, u, ver), d["xy"][u], nsurr=NS, seed=0 if s == "M2" else 1)
def shift_null(s, ver, nsh):
    d = D[s]; xy = d["xy"]; a = d["cls"]; lab = np.where(a == "immune", 1, np.where(a == "tumour", 0, 2)); tree = cKDTree(xy); c = xy.mean(0); span = xy.max(0) - xy.min(0); out = []; keepfrac = []
    def pr(u, ind):
        Zc = covs(d, u, ver); Zp = np.linalg.pinv(Zc); R = d["R"][u]; e = R - Zc @ (Zp @ R); dr = ind - Zc @ (Zp @ ind); return (dr @ e) / (np.linalg.norm(dr) * (np.linalg.norm(e, axis=0) + 1e-12) + 1e-12)
    u0 = np.where(lab < 2)[0]; r_obs = pr(u0, lab[u0].astype(float))
    for _ in range(nsh):
        th = rng.uniform(0, 2 * np.pi); Rm = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]]); t = rng.uniform(-0.25, 0.25, 2) * span
        src = (xy - c - t) @ Rm + c     # inverse map: position in the original field that lands on spot j
        dist, nn = tree.query(src); ok = dist < 1.5 * d["pitch"]; nl = np.where(ok, lab[nn], 2); u = np.where(nl < 2)[0]
        if (nl[u] == 1).sum() < 50 or (nl[u] == 0).sum() < 50: continue
        out.append(pr(u, nl[u].astype(float))); keepfrac.append(len(u) / len(u0))
    return r_obs, np.array(out), float(np.mean(keepfrac))
def frac(top, r_src, r_oth, z_oth): return float(((np.sign(r_src[top]) == np.sign(r_oth[top])) & (np.abs(z_oth[top]) > 1.96)).mean())
rows = []; pd.set_option("display.width", 250)
for ver in ["nuis", "nuis_imm"]:
    O = {s: obs_and_moran(s, ver) for s in D}; log(ver, "moran done")
    sh = {s: shift_null(s, ver, NSH) for s in D}; log(ver, "shift done", {s: (sh[s][1].shape[0], round(sh[s][2], 2)) for s in sh})
    for src, oth in [("M2", "M5"), ("M5", "M2")]:
        top = np.argsort(-np.abs(O[src]["z"]))[:100]; alle = np.arange(len(com)); r_s, r_o, z_o = O[src]["r"], O[oth]["r"], O[oth]["z"]
        obs = frac(top, r_s, r_o, z_o); ref = frac(alle, r_s, r_o, z_o); sd_o = O[oth]["null_sd"]; Nm_o = O[oth]["null"]
        n1 = np.array([frac(top, r_s, Nm_o[i], Nm_o[i] / sd_o) for i in range(len(Nm_o))])
        Nm_s = O[src]["null"]; sd_s = O[src]["null_sd"]; n2 = []
        for i in range(0, len(Nm_s), 3):
            zs = Nm_s[i] / sd_s; tp = np.argsort(-np.abs(zs))[:100]; n2.append(frac(tp, Nm_s[i], r_o, z_o))
        n2 = np.array(n2); perm = rng.permutation(len(Nm_o)); n3 = []
        for i in range(0, len(Nm_s), 3):
            zs = Nm_s[i] / sd_s; tp = np.argsort(-np.abs(zs))[:100]; n3.append(frac(tp, Nm_s[i], Nm_o[perm[i]], Nm_o[perm[i]] / sd_o))
        n3 = np.array(n3)
        # N4 region shift (other section's labels shifted; src top-100 fixed) and src selection re-drawn from its shifted fields
        r_ob, S_o, kf_o = sh[oth]; sd4 = S_o.std(0) + 1e-9; z4_obs = r_ob / sd4; obs4 = frac(top, r_s, r_ob, z4_obs); ref4 = frac(alle, r_s, r_ob, z4_obs)
        n4 = np.array([frac(top, r_s, S_o[i], S_o[i] / sd4) for i in range(len(S_o))])
        r_bs, S_s, kf_s = sh[src]; sds = S_s.std(0) + 1e-9; n4b = []
        for i in range(len(S_s)): tp = np.argsort(-np.abs(S_s[i] / sds))[:100]; n4b.append(frac(tp, S_s[i], r_o, z_o))
        n4b = np.array(n4b)
        rho_obs = float(np.corrcoef(rankdata(r_s), rankdata(r_o))[0, 1]); rho_n1 = np.array([np.corrcoef(rankdata(r_s), rankdata(Nm_o[i]))[0, 1] for i in range(0, len(Nm_o), 10)]); rho_n4 = np.array([np.corrcoef(rankdata(r_s), rankdata(S_o[i]))[0, 1] for i in range(len(S_o))])
        for nm, nul in [("N1 Moran surrogates of the other section", n1), ("N2 Moran surrogates of the source section (re-selected top-100)", n2), ("N3 both sections Moran surrogates", n3), ("N4a region shift of the other section", n4), ("N4b region shift of the source section (re-selected)", n4b)]:
            rows.append(dict(version=ver, source=src, other=oth, null=nm, n_null=len(nul), observed_top100_validated_Moran_z=obs, reference_all_genes_Moran_z=ref, observed_top100_validated_shift_z=obs4, reference_all_genes_shift_z=ref4, null_mean=nul.mean(), null_p95=np.quantile(nul, .95), null_max=nul.max(), p_empirical=(1 + (nul >= obs).sum()) / (1 + len(nul)), mean_kept_fraction_shift=kf_o))
        rows.append(dict(version=ver, source=src, other=oth, null="rank-corr of r across genes (observed vs N1 mean/p95 vs N4 mean/p95)", observed_top100_validated_Moran_z=rho_obs, null_mean=rho_n1.mean(), null_p95=np.quantile(rho_n1, .95), null_max=rho_n1.max(), p_empirical=np.nan, reference_all_genes_Moran_z=rho_n4.mean(), reference_all_genes_shift_z=np.quantile(rho_n4, .95), n_null=len(rho_n4)))
        log(ver, src, "->", oth, "obs", round(obs, 3), "ref", round(ref, 3), "obs(shift z)", round(obs4, 3), "ref(shift z)", round(ref4, 3), "| null means N1 %.3f N2 %.3f N3 %.3f N4a %.3f N4b %.3f | max N1 %.2f N4a %.2f" % (n1.mean(), n2.mean(), n3.mean(), n4.mean(), n4b.mean(), n1.max(), n4.max()), "rho obs %.3f null N1 mean %.3f N4 mean %.3f" % (rho_obs, rho_n1.mean(), rho_n4.mean()))
R = pd.DataFrame(rows); R.to_csv("results/133_gene_replication_spatial_null.csv", index=False, float_format="%.4g"); log("\n" + R.round(3).to_string(index=False)); log("done")
