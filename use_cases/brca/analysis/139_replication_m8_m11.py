#!/usr/bin/env python
"""[139: extend script 133 (immune-stroma vs tumour gene replication, nulls keeping spatial structure) to GEO GSE213688 sections M8 (GSM6592055, CL-like) and M11 (GSM6592058, CL-like), plus M2/M5 re-run.]
Same method as 133 (contrast, covariates 'nuis' / 'nuis_imm', 3,000 Moran spectral surrogates, 1,000 region shifts, statistic = fraction of source top-100 genes (by |z|) with same sign and |z|>1.96 in the other section). Differences to 133:
 - sections M2, M5 (raw h5ad on disk) and M8, M11 (GEO files in results/139_geo_m8_m11/: filtered_feature_bc_matrix.h5, tissue_positions_list, pathologist_annotations); all 12 directed pairs of the 4 sections.
 - Moran contrast computed once per section on all its genes, then restricted to the pair's common genes (null per gene is identical to 133: same seed, same sign draws; seeds M2 0, M5 1, M8 2, M11 3).
 - Region-shift draws use one RNG per (section, version) (seed 1000+10*section index+version index) so results do not depend on pair order; M2/M5 shift numbers therefore differ slightly from 133.
 - FIX of 133's flaw: N4a (region shift of the OTHER section) is compared with the observed fraction judged under the SAME shift z (observed_top100_validated_shift_z); N1-N3 and N4b use the Moran-z observed value. Column observed_for_p says which.
 - Class maps M8: Lymphoid stroma -> immune, In situ Carcinoma* -> tumour, Fibrous stroma -> fibrous; M11: Lymphocytes -> immune, In Situ Carcinoma -> tumour, Fibrosis -> fibrous (other classes dropped).
Outputs: results/139_replication_m8_m11.csv, .log. Run: python 139_replication_m8_m11.py"""
import sys, time, numpy as np, pandas as pd, h5py, scipy.sparse as sp
from scipy.stats import rankdata
from scipy.spatial import cKDTree
sys.path.insert(0, "/path/to/SWARM/use_cases/heart_avn/analysis"); sys.path.insert(0, "/path/to/SWARM/use_cases/mtg/analysis")
from spatial_contrast import contrast; from common import read_obs
t0 = time.time(); log = lambda *a: print(f"[{time.time() - t0:5.0f}s]", *a, flush=True)
RAW = "/path/to/swarm_data/01_raw_data/human_breast_cancer"; G = "/path/to/SWARM/use_cases/brca/analysis/results/139_geo_m8_m11"; NS, NSH = 3000, 1000
SEC = {"M2": ("h5ad", "GSM6592049_M2", {"Tumor stroma fibrous": "fibrous", "Tumor stroma with inflammation": "immune", "Tumor cells": "tumour"}, 0), "M5": ("h5ad", "GSM6592052_M5", {"Fibrosis": "fibrous", "High TILs Stroma": "immune", "Tumour Cells": "tumour"}, 1),
       "M8": ("geo", "GSM6592055_M8", {"Fibrous stroma": "fibrous", "Lymphoid stroma": "immune", "In situ Carcinoma*": "tumour"}, 2), "M11": ("geo", "GSM6592058_M11", {"Fibrosis": "fibrous", "Lymphocytes": "immune", "In Situ Carcinoma": "tumour"}, 3)}
IMM = "PTPRC CD3E CD8A CD74 MS4A1".split(); D = {}
def load_geo(fn):
    f = h5py.File(f"{G}/{fn}_filtered_feature_bc_matrix.h5", "r")["matrix"]; shp = tuple(f["shape"][:]); X = sp.csc_matrix((f["data"][:], f["indices"][:], f["indptr"][:]), shape=shp).T.tocsr()   # spots x genes
    bc = np.asarray([b.decode() for b in f["barcodes"][:]], object); sym = np.asarray([b.decode() for b in f["features"]["name"][:]], object)
    pos = pd.read_csv(f"{G}/{fn}_tissue_positions_list.csv.gz", header=None, index_col=0); an = pd.read_csv(f"{G}/{fn}_pathologist_annotations.csv.gz", index_col=0).Annotations
    xy = pos.loc[bc, [5, 4]].values.astype(float); lab = an.reindex(bc); return X, sym, xy, lab
for s, (kind, fn, cmap, _) in SEC.items():
    if kind == "h5ad":
        f = h5py.File(f"{RAW}/{fn}.h5ad", "r"); o = read_obs(f, ["pathologist_annotation"]); v = f["var"]["feature_name"]; cats = np.asarray([x.decode() if isinstance(x, bytes) else x for x in v["categories"][:]], object); sym = np.asarray([str(x).split("_ENSG")[0] for x in cats[v["codes"][:]]], object)
        g = f["X"]; X = sp.csr_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=tuple(f["X"].attrs["shape"])); xy = f["obsm"]["spatial"][:].astype(float); lab = o.pathologist_annotation
    else: X, sym, xy, lab = load_geo(fn)
    pitch = float(np.median(cKDTree(xy).query(xy, k=2)[0][:, 1])); log(s, "annotation classes (all spots):", dict(lab.value_counts(dropna=False)))
    cls = lab.map(cmap).values; keep = np.where(pd.notna(cls))[0]; Xk = X[keep]; tot = np.asarray(Xk.sum(1)).ravel(); Xn = sp.diags(1e4 / np.maximum(tot, 1)) @ Xk; Xn.data = np.log1p(Xn.data)
    det = np.asarray((Xk > 0).mean(0)).ravel() >= 0.05; Xd = Xn.tocsc()[:, det].toarray().astype(np.float32); gn = sym[det]; _, first = np.unique(gn, return_index=True); kk = np.sort(first); Xd, gn = Xd[:, kk], list(gn[kk])
    Z = (Xd - Xd.mean(0)) / (Xd.std(0) + 1e-9); gi = {g_: i for i, g_ in enumerate(gn)}; imm = Z[:, [gi[g_] for g_ in IMM if g_ in gi]].mean(1)
    D[s] = dict(Z=Z, genes=gn, cls=cls[keep].astype(str), xy=xy[keep], nu=np.log10(tot + 1), pitch=pitch, imm=imm, idx=list(SEC).index(s)); D[s]["R"] = np.apply_along_axis(rankdata, 0, Z).astype(np.float64)
    log(s, "annotated spots", len(keep), "genes", len(gn), "class counts", dict(pd.Series(D[s]["cls"]).value_counts()))
    if min((D[s]["cls"] == "immune").sum(), (D[s]["cls"] == "tumour").sum()) < 50: log("STOP: section", s, "lacks >=50 immune or tumour spots"); sys.exit(1)
def covs(d, u, ver): return np.column_stack([np.ones(len(u)), d["nu"][u]] + ([d["imm"][u]] if ver == "nuis_imm" else []))
def obs_and_moran(s, ver):   # all genes of the section; seed per section
    d = D[s]; a = d["cls"]; im = np.where(a == "immune")[0]; tu = np.where(a == "tumour")[0]; u = np.r_[im, tu]; ind = np.r_[np.ones(len(im)), np.zeros(len(tu))]
    Rk = np.apply_along_axis(rankdata, 0, d["Z"][u]).astype(np.float64); return contrast(Rk, ind, covs(d, u, ver), d["xy"][u], nsurr=NS, seed=SEC[s][3])
def shift_null(s, ver, nsh):
    rng = np.random.default_rng(1000 + 10 * D[s]["idx"] + (ver == "nuis_imm"))
    d = D[s]; xy = d["xy"]; a = d["cls"]; lab = np.where(a == "immune", 1, np.where(a == "tumour", 0, 2)); tree = cKDTree(xy); c = xy.mean(0); span = xy.max(0) - xy.min(0); out = []; keepfrac = []
    def pr(u, ind):
        Zc = covs(d, u, ver); Zp = np.linalg.pinv(Zc); R = d["R"][u]; e = R - Zc @ (Zp @ R); dr = ind - Zc @ (Zp @ ind); return ((dr @ e) / (np.linalg.norm(dr) * (np.linalg.norm(e, axis=0) + 1e-12) + 1e-12)).astype(np.float32)
    u0 = np.where(lab < 2)[0]; r_obs = pr(u0, lab[u0].astype(float))
    for _ in range(nsh):
        th = rng.uniform(0, 2 * np.pi); Rm = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]]); t = rng.uniform(-0.25, 0.25, 2) * span
        src = (xy - c - t) @ Rm + c
        dist, nn = tree.query(src); ok = dist < 1.5 * d["pitch"]; nl = np.where(ok, lab[nn], 2); u = np.where(nl < 2)[0]
        if (nl[u] == 1).sum() < 50 or (nl[u] == 0).sum() < 50: continue
        out.append(pr(u, nl[u].astype(float))); keepfrac.append(len(u) / len(u0))
    return r_obs, np.array(out), float(np.mean(keepfrac))
def frac(top, r_src, r_oth, z_oth): return float(((np.sign(r_src[top]) == np.sign(r_oth[top])) & (np.abs(z_oth[top]) > 1.96)).mean())
rows = []; pd.set_option("display.width", 250); rngp = np.random.default_rng(7)
for ver in ["nuis", "nuis_imm"]:
    O = {}; sh = {}
    for s in D: O[s] = obs_and_moran(s, ver); log(ver, s, "moran done")
    for s in D: sh[s] = shift_null(s, ver, NSH); log(ver, s, "shift done", sh[s][1].shape[0], round(sh[s][2], 2))
    for src in D:
      for oth in D:
        if src == oth: continue
        com = [g for g in D[src]["genes"] if g in set(D[oth]["genes"])]; ci = {s_: np.array([D[s_]["genes"].index(g) for g in com]) for s_ in (src, oth)}; ng = len(com)
        sub = lambda s_, x: x[..., ci[s_]]
        r_s, z_s = sub(src, O[src]["r"]), sub(src, O[src]["z"]); r_o, z_o = sub(oth, O[oth]["r"]), sub(oth, O[oth]["z"])
        top = np.argsort(-np.abs(z_s))[:100]; alle = np.arange(ng)
        obs = frac(top, r_s, r_o, z_o); ref = frac(alle, r_s, r_o, z_o); sd_o = sub(oth, O[oth]["null_sd"]); Nm_o = O[oth]["null"][:, ci[oth]]; Nm_s = O[src]["null"][:, ci[src]]; sd_s = sub(src, O[src]["null_sd"])
        n1 = np.array([frac(top, r_s, Nm_o[i], Nm_o[i] / sd_o) for i in range(len(Nm_o))])
        n2 = []
        for i in range(0, len(Nm_s), 3):
            zs = Nm_s[i] / sd_s; tp = np.argsort(-np.abs(zs))[:100]; n2.append(frac(tp, Nm_s[i], r_o, z_o))
        n2 = np.array(n2); perm = rngp.permutation(len(Nm_o)); n3 = []
        for i in range(0, len(Nm_s), 3):
            zs = Nm_s[i] / sd_s; tp = np.argsort(-np.abs(zs))[:100]; n3.append(frac(tp, Nm_s[i], Nm_o[perm[i]], Nm_o[perm[i]] / sd_o))
        n3 = np.array(n3)
        r_ob, S_o, kf_o = sh[oth]; r_ob = sub(oth, r_ob); S_o = S_o[:, ci[oth]]; sd4 = S_o.std(0) + 1e-9; z4_obs = r_ob / sd4; obs4 = frac(top, r_s, r_ob, z4_obs); ref4 = frac(alle, r_s, r_ob, z4_obs)
        n4 = np.array([frac(top, r_s, S_o[i], S_o[i] / sd4) for i in range(len(S_o))])
        r_bs, S_s, kf_s = sh[src]; S_s = S_s[:, ci[src]]; sds = S_s.std(0) + 1e-9; n4b = []
        for i in range(len(S_s)): tp = np.argsort(-np.abs(S_s[i] / sds))[:100]; n4b.append(frac(tp, S_s[i], r_o, z_o))
        n4b = np.array(n4b)
        rho_obs = float(np.corrcoef(rankdata(r_s), rankdata(r_o))[0, 1]); rho_n1 = np.array([np.corrcoef(rankdata(r_s), rankdata(Nm_o[i]))[0, 1] for i in range(0, len(Nm_o), 10)]); rho_n4 = np.array([np.corrcoef(rankdata(r_s), rankdata(S_o[i]))[0, 1] for i in range(len(S_o))])
        for nm, nul, ob in [("N1 Moran surrogates of the other section", n1, obs), ("N2 Moran surrogates of the source section (re-selected top-100)", n2, obs), ("N3 both sections Moran surrogates", n3, obs), ("N4a region shift of the other section (fixed top-100; observed under shift z)", n4, obs4), ("N4b region shift of the source section (re-selected; observed Moran z)", n4b, obs)]:
            rows.append(dict(version=ver, source=src, other=oth, n_common_genes=ng, null=nm, n_null=len(nul), observed_for_p=ob, observed_top100_validated_Moran_z=obs, reference_all_genes_Moran_z=ref, observed_top100_validated_shift_z=obs4, reference_all_genes_shift_z=ref4, null_mean=nul.mean(), null_p95=np.quantile(nul, .95), null_max=nul.max(), p_empirical=(1 + (nul >= ob).sum()) / (1 + len(nul)), mean_kept_fraction_shift_other=kf_o))
        rows.append(dict(version=ver, source=src, other=oth, n_common_genes=ng, null="rank-corr of r across genes (observed vs N1 mean/p95 vs N4 mean/p95)", observed_top100_validated_Moran_z=rho_obs, null_mean=rho_n1.mean(), null_p95=np.quantile(rho_n1, .95), null_max=rho_n1.max(), reference_all_genes_Moran_z=rho_n4.mean(), reference_all_genes_shift_z=np.quantile(rho_n4, .95), n_null=len(rho_n4)))
        log(ver, src, "->", oth, "ng", ng, "obs", round(obs, 3), "ref", round(ref, 3), "obs(shift z)", round(obs4, 3), "ref(shift z)", round(ref4, 3), "| null means N1 %.3f N2 %.3f N3 %.3f N4a %.3f N4b %.3f | p N2 %.4f N4a %.4f N4b %.4f" % (n1.mean(), n2.mean(), n3.mean(), n4.mean(), n4b.mean(), (1 + (n2 >= obs).sum()) / (1 + len(n2)), (1 + (n4 >= obs4).sum()) / (1 + len(n4)), (1 + (n4b >= obs).sum()) / (1 + len(n4b))), "rho obs %.3f" % rho_obs)
    pd.DataFrame(rows).to_csv("results/139_replication_m8_m11.csv", index=False, float_format="%.4g")
R = pd.DataFrame(rows); R.to_csv("results/139_replication_m8_m11.csv", index=False, float_format="%.4g"); log("done")
