"""Spatially honest class contrast for many features.
Statistic: partial correlation r between the class indicator d and each feature's rank vector given covariates Z (Frisch-Waugh: BOTH d and the ranks are residualised on Z).
Null: Moran spectral randomisation (Wagner and Dray 2015; the idea of BrainSMASH/BrainSpace surrogates). The reduced-model residuals e (feature ranks residualised on Z) are expanded in the eigenvectors V of the double-centred symmetric kNN spatial weight matrix of the spots in the contrast;
a surrogate multiplies each eigen-coefficient by a random sign (same signs for all features, so cross-feature correlation and programme scores stay valid), which keeps the spatial power spectrum (autocorrelation) of every feature and breaks its relation to the class labels.
r_s = (V^T d_res . (s * V^T e)) / (|M d_s| |e|) for every surrogate s, all features at once, where d_s = V (s * V^T d_res) and M d_s is the surrogate residualised on Z again. z = r_obs / sd(r_null); p from the empirical distribution (resolution 1/(1+NSURR)) and p_z from the normal approximation of the null (used for BH when the empirical resolution is too coarse)."""
import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import rankdata, norm
def bh(p):
    p = np.asarray(p, float); o = np.argsort(p); q = np.empty(len(p)); q[o] = np.minimum.accumulate((p[o] * len(p) / (np.arange(len(p)) + 1))[::-1])[::-1]; return np.minimum(q, 1)
def clr_pcs(F, npc):
    F = np.nan_to_num(np.asarray(F, float)); F = np.clip(F, 1e-4, None); L = np.log(F / F.sum(1, keepdims=True)); L = L - L.mean(1, keepdims=True); L = L - L.mean(0)
    U, S, Vt = np.linalg.svd(L, full_matrices=False); return U[:, :npc] * S[:npc]
def eigvecs(xy, k=6):
    n = len(xy); nb = cKDTree(xy).query(xy, k=k + 1)[1][:, 1:]; W = np.zeros((n, n)); W[np.repeat(np.arange(n), k), nb.ravel()] = 1.0; W = np.maximum(W, W.T); H = np.eye(n) - 1.0 / n
    w, V = np.linalg.eigh(H @ W @ H); return V[:, np.abs(w) > 1e-8]
def contrast(Rk, d, Z, xy, nsurr=5000, k=6, seed=0, chunk=500):
    """Rk: n x F rank matrix; d: 0/1 class indicator; Z: n x q covariates (with intercept); xy: n x 2. Returns dict of arrays over features."""
    rng = np.random.default_rng(seed); n = len(d); Zp = np.linalg.pinv(Z)
    e = Rk - Z @ (Zp @ Rk); dres = d.astype(float) - Z @ (Zp @ d.astype(float)); ne = np.linalg.norm(e, axis=0) + 1e-12; nd = np.linalg.norm(dres) + 1e-12
    r = (dres @ e) / (nd * ne); V = eigvecs(xy, k); a = V.T @ dres; E = V.T @ e; m = V.shape[1]; null = np.empty((nsurr, Rk.shape[1]), np.float32)
    U, sv, _ = np.linalg.svd(Z, full_matrices=False); Qz = U[:, sv > sv.max() * max(Z.shape) * np.finfo(float).eps]; QV = Qz.T @ V; aa = float(a @ a)
    for i in range(0, nsurr, chunk):
        sa = rng.choice([-1.0, 1.0], size=(min(chunk, nsurr - i), m)) * a; nrm = np.sqrt(np.maximum(aa - ((sa @ QV.T) ** 2).sum(1), 1e-24))
        null[i:i + len(sa)] = (sa @ E) / (nrm[:, None] * ne[None, :])
    sd = null.std(0) + 1e-9; z = r / sd; p_emp = (1 + (np.abs(null) >= np.abs(r)[None, :]).sum(0)) / (1 + nsurr); p_z = 2 * norm.sf(np.abs(z))
    return dict(r=r, z=z, p=p_emp, p_z=p_z, null_sd=sd, null_median=np.median(null, 0), null=null)
