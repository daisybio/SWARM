#!/usr/bin/env python
"""[159: the live-tool numbers of the BRCA use case, recomputed with the backend's own
Group Contrast functions on an M2 object.]

Every number is what the web tool shows: backend/group_contrast.py compute_group_contrast / compute_cross_section_contrast,
default 3,000 Moran spectral surrogates, seed 0, BH within the layer. Fibrous vs lymphocyte-rich stroma per section:
  M2  "Tumor stroma fibrous" vs "Tumor stroma with inflammation"     M5  "Fibrosis" vs "High TILs Stroma"
  M8  "Fibrous stroma" vs "Lymphoid stroma"                           M11 "Fibrosis" vs "Lymphocytes"
Analyses:
  cross-section PROGENy, depth / depth + composition: JAK-STAT r, z, p per section, median z, rank; TGF-beta z per section
  M2 PROGENy JAK-STAT: unadjusted and depth-adjusted r, z, q
  M2 gene layer (1,000 most variable genes): genes at q<0.05, min q, max |r| among them, top genes; none / depth / depth+comp
  M2 depth + composition: LIANA ligand-receptor (pairs at q<0.05 of 497, THBS1-LRP1, THBS1-SDC1), GENIE3 IKZF1 regulon
  (VIPER, AUCell, GSVA, ssGSEA), SPONGE modules at q<0.05 per method, ULM TFs at q<0.05
Run: python 159_m2_live_numbers_allspots.py <tag> [m2_h5ad]   (default m2 = backend/data/brca_visium/adata.h5ad)
Outputs: results/159_m2_live_numbers_allspots_<tag>.csv and .log (stdout)
"""
import sys, pathlib
import numpy as np, pandas as pd, anndata as ad
HERE = pathlib.Path(__file__).resolve().parent; REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "backend"))
import group_contrast as gc

TAG = sys.argv[1] if len(sys.argv) > 1 else "run"
M2 = sys.argv[2] if len(sys.argv) > 2 else str(REPO / "backend/data/brca_visium/adata.h5ad")
D = REPO / "backend" / "data"
SECTIONS = [("M2", M2, "Tumor stroma fibrous", "Tumor stroma with inflammation"),
            ("M5", str(D / "brca_visium_m5/adata.h5ad"), "Fibrosis", "High TILs Stroma"),
            ("M8", str(D / "brca_visium_m8/adata.h5ad"), "Fibrous stroma", "Lymphoid stroma"),
            ("M11", str(D / "brca_visium_m11/adata.h5ad"), "Fibrosis", "Lymphocytes")]
def load(p):
    """Read an h5ad the way the backend serves it (main.py: liana_columns names the LIANA cosine matrices, which the
    GEO-built sections store as plain arrays; without this the Group Contrast does not offer those layers)."""
    a = ad.read_h5ad(p)
    for key, cols in {"ligand_receptor_cosine_similarity": "ligand_receptor",
                      "cell_comp_tf_activity_cosine_similarity": "cell_comp_tf_activity"}.items():
        if key in a.obsm and not isinstance(a.obsm[key], pd.DataFrame) and cols in a.uns.get("liana_columns", {}):
            a.obsm[key] = pd.DataFrame(np.asarray(a.obsm[key]), columns=list(a.uns["liana_columns"][cols]), index=a.obs_names)
    return a
ADS = {lab: load(p) for lab, p, _, _ in SECTIONS}
a2 = ADS["M2"]
print(f"[159 {TAG}] M2 = {M2}: {a2.n_obs} spots", flush=True)
rows = []
def rec(analysis, feature, **kw):
    rows.append(dict(tag=TAG, analysis=analysis, feature=feature, **kw))

def find(features, *needles):
    for i, f in enumerate(features):
        s = (str(f.get("name")) + " " + str(f.get("id"))).upper()
        if all(n.upper() in s for n in needles):
            return i, f
    return None, None

# cross-section PROGENy
secs = [dict(label=lab, dataset_id=lab, adata=ADS[lab], group_col="pathologist_annotation", group1=g1, group2=g2,
             section_info=None) for lab, _, g1, g2 in SECTIONS]
for adj, comp in [("depth", False), ("depth+comp", True)]:
    res = gc.compute_cross_section_contrast(secs, "pathway", comp, True)
    for rank, f in enumerate(res["features"], 1):
        if any(k in f["name"].upper() for k in ("JAK", "TGF")):
            zs = [s["z"] for s in f["sections"]]
            print(f"[cross {adj}] {f['name']}: rank {rank} median_z {f['median_z']:.2f} n_same {f['n_same']} n_strong {f['n_strong']} | "
                  + " ".join(f"{lab} r={s['r']:.3f} z={s['z']:.2f} p={s['p']:.4f} q={s['q']:.3f}" for (lab, *_), s in zip(SECTIONS, f["sections"])), flush=True)
            for (lab, *_), s in zip(SECTIONS, f["sections"]):
                rec(f"cross_pathway_{adj}", f["name"], section=lab, rank=rank, median_z=f["median_z"], **s)
    print(f"[cross {adj}] n per section: " + ", ".join(f"{s['label']} {s['n1']}/{s['n2']}" for s in res["sections"]), flush=True)

def m2(category, comp, depth):
    return gc.compute_group_contrast(a2, "pathologist_annotation", SECTIONS[0][2], SECTIONS[0][3], category, comp, depth)

# M2 PROGENy JAK-STAT
for adj, comp, depth in [("none", False, False), ("depth", False, True), ("depth+comp", True, True)]:
    r = m2("pathway", comp, depth); i, f = find(r["features"], "JAK")
    print(f"[M2 pathway {adj}] n={r['n1']}/{r['n2']} JAK-STAT rank {i+1} r={f['r']:.3f} z={f['z']:.2f} p={f['p']:.4f} q={f['q']:.4f} auc={f['auc']:.3f}", flush=True)
    rec(f"m2_pathway_{adj}", f["name"], section="M2", rank=i + 1, **{k: f[k] for k in ("r", "z", "p", "q", "auc")})

# M2 gene layer
for adj, comp, depth in [("none", False, False), ("depth", False, True), ("depth+comp", True, True)]:
    r = m2(gc.GENE_LAYER, comp, depth); F = pd.DataFrame(r["features"]); sig = F[F.q < 0.05]
    mx = float(sig.r.abs().max()) if len(sig) else float("nan")
    print(f"[M2 genes {adj}] {len(sig)}/{len(F)} at q<0.05, min q {F.q.min():.4f}, max |r| among them {mx:.3f}, "
          f"top {F.head(6)[['symbol', 'r', 'q']].round(3).values.tolist()}", flush=True)
    rec(f"m2_genes_{adj}", "summary", section="M2", n_sig=len(sig), n_feat=len(F), min_q=F.q.min(), max_abs_r_sig=mx)

# M2 depth + composition: LIANA, GENIE3 IKZF1, SPONGE, ULM
r = m2("ligand_receptor_cosine_similarity", True, True); F = r["features"]
nsig = sum(f["q"] < 0.05 for f in F)
print(f"[M2 LR depth+comp] {nsig}/{len(F)} at q<0.05; top {[(f['name'], round(f['r'], 3), round(f['auc'], 3), round(f['q'], 3)) for f in F[:4]]}", flush=True)
rec("m2_LR_depth+comp", "summary", section="M2", n_sig=nsig, n_feat=len(F))
for pair in (("THBS1", "LRP1"), ("THBS1", "SDC1")):
    i, f = find(F, *pair)
    if f is None:
        print(f"[M2 LR depth+comp] {'-'.join(pair)} not found", flush=True); continue
    print(f"[M2 LR depth+comp] {f['name']}: rank {i+1} r={f['r']:.3f} auc={f['auc']:.3f} q={f['q']:.4f}", flush=True)
    rec("m2_LR_depth+comp", f["name"], section="M2", rank=i + 1, **{k: f[k] for k in ("r", "z", "p", "q", "auc")})
for lab, cat in [("VIPER", "viper_scores_genie3"), ("AUCell", "tf_activity"), ("GSVA", "spongeffects_GSVA_scores_genie3"),
                 ("ssGSEA", "spongeffects_ssGSEA_scores_genie3")]:
    try:
        r = m2(cat, True, True)
    except Exception as e:
        print(f"[M2 GENIE3 {lab}] {type(e).__name__}: {e}", flush=True); continue
    i, f = find(r["features"], "IKZF1")
    if f is None:
        print(f"[M2 GENIE3 {lab}] IKZF1 not found", flush=True); continue
    print(f"[M2 GENIE3 {lab} depth+comp] IKZF1 rank {i+1} r={f['r']:.3f} auc={f['auc']:.3f} q={f['q']:.4f}", flush=True)
    rec(f"m2_genie3_{lab}_depth+comp", f["name"], section="M2", rank=i + 1, **{k: f[k] for k in ("r", "z", "p", "q", "auc")})
for lab, cat in [("AUCell", "aucell_scores_sponge"), ("GSVA", "spongeffects_GSVA_scores_sponge"),
                 ("ssGSEA", "spongeffects_ssGSEA_scores_sponge"), ("ULM", "tf_activity_score_ulm")]:
    try:
        r = m2(cat, True, True)
    except Exception as e:
        print(f"[M2 {lab}] {type(e).__name__}: {e}", flush=True); continue
    F = r["features"]; nsig = sum(f["q"] < 0.05 for f in F)
    print(f"[M2 {cat} depth+comp] {nsig}/{len(F)} at q<0.05", flush=True)
    rec(f"m2_{cat}_depth+comp", "summary", section="M2", n_sig=nsig, n_feat=len(F))

out = HERE / "results" / f"159_m2_live_numbers_allspots_{TAG}.csv"
pd.DataFrame(rows).to_csv(out, index=False); print("wrote", out.relative_to(REPO), flush=True)
