#!/usr/bin/env python
"""32: inputs for notebook 33 (dev-like <-> injury-response axis, chromatin along it, space). All four GBM multiome/Visium samples + AT10 Xenium.

Axis (per malignant nucleus, from RNA only):
  A_RNA   = global dev-like <-> injury axis = mean z(injury genes) - mean z(dev genes). Gene sets learned LEAVE-ONE-SAMPLE-OUT from Wilcoxon DE of
            injury states (AC-gliosis-like, Gliosis-like, Hypoxic) vs OPC/NPC dev-like states (OPC-like, OPC-NPC-like, OPC-neuronal-like, NPC-neuronal-like)
            in the OTHER samples; AC-progenitor-like is NOT used for training (its position on the axis is a test). DE on G1 nuclei only, at most 400 nuclei
            per state (balanced; dev-like states cycle more, so cycling would otherwise dominate the contrast). Only samples with >=100 nuclei per arm are sources
            (at11_1a has 93 injury nuclei -> never a source). Gene must have log2FC > 0.25 with the same sign in every source, be more expressed in its malignant arm
            than in any TME type (x1.5, so the set also works on Visium spots), and not correlate with a cell-cycle score (Pearson r < 0.1 in every source);
            detected in >= 10% of its arm's nuclei; top 50 up / 50 down by mean Wilcoxon z. Excluded: TF genes (all JASPAR motif TFs), immediate-early/heat-shock genes (incl. FOS/JUN family),
            HIF-target read-out genes, Tirosh S/G2M genes and other cell-cycle genes, mitochondrial and ribosomal genes -> TF RNA, AP-1 RNA and HIF-target RNA
            stay independent read-outs.
  A_AC    = AC-lineage trajectory (the de Jong Fig. 3a transition): same construction, injury states vs AC-progenitor-like.
  A_paper = same score with the non-TF marker genes named in de Jong et al. 2026 (Fig. 1c/3a text): dev EGFR SLC1A3 AQP4 ALDH1L1 PDGFRA STMN2;
            injury ITGAV ITGB1 CDH2 JAK2 ANXA2 ANXA5 YAP1 AKAP12 IFI16 IL6R IL1R1 SERPINE1 VIM VEGFA HILPDA BNIP3L.  A_paper_AC: dev part = EGFR SLC1A3 AQP4 ALDH1L1.
  Xenium (315 genes): sets learned on all source samples, restricted to the panel, log2FC > 0.25 in >= 2 of 3 sources, no TME filter, top 15.
  Label-free checks: PCA (2000 HVGs from the allowed genes, all malignant nuclei), diffusion pseudotime from the most dev-like nucleus, UMAP.
Chromatin: pipeline chromVAR deviation z per nucleus (720 JASPAR motifs) + motif -> TF table.  Regulons: GRNBoost2 (pipeline input network), top-200 targets
  per TF of interest, ULM t-value per nucleus (decoupler's ulm re-implemented: t of the slope of expression on target weight, non-targets weight 0).
Space: measured Visium (live dissociated h5ad, counts layer): same gene-set scores per spot, c2l coarse abundances, IvyGAP overlaps, distances
  (annotated necrotic zone, measured HIF-target hotspot = top 10%, tissue edge); pipeline Tangram mapping -> expected distance / IvyGAP share per nucleus,
  mapped mean axis per spot.  Xenium AT10-BRA-5-FO-1/-2: panel-restricted axis (sets learned on all eligible samples, restricted to the 315 panel genes).
Outputs: /path/to/swarm_data/03_job_data/gbm_axis/  (nuclei_<s>.parquet, chromvar_<s>.parquet, spots_<s>.parquet, xenium_<sec>.parquet,
  de_<s>.parquet, means_<s>.parquet, gene_sets.json, motif_tf.csv, regulon_<s>.parquet)
Run: python 32_axis_prep.py  (log results/32_axis_prep.log)"""
import os, re, sys, json, time, numpy as np, pandas as pd, anndata as ad, scanpy as sc, scipy.sparse as sp
from scipy.spatial import cKDTree
from scipy.stats import spearmanr, rankdata
pd.options.mode.chained_assignment = None
sc.settings.n_jobs = int(os.environ.get("OMP_NUM_THREADS", 4)); sc.settings.verbosity = 1
t0 = time.time(); log = lambda *a: print(f"[{time.time() - t0:7.0f}s]", *a, flush=True)
W = "/path/to/nextflow_work/"; D = "/path/to/swarm_data"; G = f"{D}/01_raw_data/human_brain_glioblastoma"
OUT = f"{D}/03_job_data/gbm_axis"; os.makedirs(OUT, exist_ok=True)
SAMPLES = {  # pipeline work dirs (nextflow log): RDS_TO_H5AD, TANGRAM_MAPPING, CHROMVAR; GRN = pipeline grn_path
    "at10_4a": dict(res="5e/e6a82d01ca0b228c4fbc0ad058f798", map="64/e5e40b48760e496290e3c8185a32e5", cv="c0/90cad6f836de80bc757fd67b6cd63f", grn="grn_at10/grn_at10_grnboost2.csv"),
    "at10_2a": dict(res="49/51d657a27f0a21f708fc00fd8474d5", map="17/4a6b8303c8ccffbf1475de00d3c64a", cv="a3/3b8864ce37633dd77d5d2fc13d96e5", grn="grn_at10/grn_at10_grnboost2.csv"),
    "at3_3c": dict(res="d6/c0e16b441cbd20cc7e89588ac49a36", map="39/3a80572b8d665ef32421add68940ec", cv="81/2b5654b4b778ef0e7b2ad656372081", grn="grn_at3/grn_at3_grnboost2.csv"),
    "at11_1a": dict(res="5c/f839b1c15de01c2a4eca71342d077c", map="ca/d6583d10d6510f2cfe26c150023af0", cv="32/2a5a6821e82255d27a7644c47a3005", grn="grn_at11/grn_at11_grnboost2.csv"),
}
XENIUM = {"FO-1": f"{D}/02_processed_data/human_brain_glioblastoma/xenium/AT10-BRA-5-FO-1_xenium.h5ad", "FO-2": f"{D}/02_processed_data/human_brain_glioblastoma/xenium/AT10-BRA-5-FO-2_xenium.h5ad"}
DEV = ["OPC-like", "OPC-NPC-like", "OPC-neuronal-like", "NPC-neuronal-like", "AC-progenitor-like"]; INJ = ["AC-gliosis-like", "Gliosis-like", "Hypoxic"]; MAL = DEV + INJ + ["Proliferative"]
DEV_GLOB = DEV[:4]; ARMS = {"glob": (INJ, DEV_GLOB), "ac": (INJ, ["AC-progenitor-like"])}; PAPER_AC = ["EGFR", "SLC1A3", "AQP4", "ALDH1L1"]
TIROSH = ("MCM5 PCNA TYMS FEN1 MCM2 MCM4 RRM1 UNG GINS2 MCM6 CDCA7 DTL PRIM1 UHRF1 MLF1IP CENPU HELLS RFC2 RPA2 NASP RAD51AP1 GMNN WDR76 SLBP CCNE2 UBR7 POLD3 MSH2 ATAD2 RAD51 "
          "RRM2 CDC45 CDC6 EXO1 TIPIN DSCC1 BLM CASP8AP2 USP1 CLSPN POLA1 CHAF1B BRIP1 E2F8 HMGB2 CDK1 NUSAP1 UBE2C BIRC5 TPX2 TOP2A NDC80 CKS2 NUF2 CKS1B MKI67 TMPO CENPF TACC3 "
          "FAM64A PIMREG SMC4 CCNB2 CKAP2L CKAP2 AURKB BUB1 KIF11 ANP32E TUBB4B GTSE1 KIF20B HJURP CDCA3 HN1 JPT1 CDC20 TTK CDC25C KIF2C RANGAP1 NCAPD2 DLGAP5 CDCA2 CDCA8 ECT2 KIF23 "
          "HMMR AURKA PSRC1 ANLN LBR CKAP5 CENPE NEK2 G2E3 GAS2L3 CBX5 CENPA").split()
NBAL = 400
PAPER_DEV = ["EGFR", "SLC1A3", "AQP4", "ALDH1L1", "PDGFRA", "STMN2"]
PAPER_INJ = ["ITGAV", "ITGB1", "CDH2", "JAK2", "ANXA2", "ANXA5", "YAP1", "AKAP12", "IFI16", "IL6R", "IL1R1", "SERPINE1", "VIM", "VEGFA", "HILPDA", "BNIP3L"]
PROGRAMS = {"dev_AC": ["EGFR", "SLC1A3", "AQP4", "ALDH1L1"], "dev_OPC": ["PDGFRA", "OLIG1"], "dev_neuronal": ["MYT1L", "STMN2"], "astrogliosis": ["ITGAV", "ITGB1", "CDH2"],
            "gliosis": ["JAK2", "STAT3", "SMARCA4", "ANXA2", "ANXA5", "YAP1", "AKAP12", "IFI16", "IL6R", "IL1R1", "SERPINE1"], "hypoxia_paper": ["HILPDA", "BNIP3L", "VEGFA"],
            "stress_paper": ["JUN", "FOS", "HSPA1B"], "gliosis_noHIF": ["ITGAV", "ITGB1", "CDH2", "ANXA2", "ANXA5", "AKAP12", "IFI16", "IL6R", "IL1R1", "SERPINE1", "VIM"]}
IEG = ("FOS FOSB JUN JUNB JUND FOSL1 FOSL2 ATF3 ATF4 EGR1 EGR2 EGR3 EGR4 IER2 IER3 IER5 NR4A1 NR4A2 NR4A3 DUSP1 KLF2 KLF4 KLF6 ZFP36 ZFP36L1 BTG2 CCN1 CCN2 CYR61 CTGF "
       "PPP1R15A GADD45B GADD45G SOCS3 MYC HSPA1A HSPA1B HSPA6 HSPA8 HSPB1 HSPH1 HSP90AA1 HSP90AB1 DNAJB1 DNAJA1 BAG3 HSPD1 HSPE1").split()
HIF_READOUT = "ADM NDRG1 PGK1 LDHA ENO1 SLC2A1 SLC2A3 CA9 ERO1A PDK1 BNIP3 P4HA1 P4HA2 ANKRD37 EGLN3 PFKFB3 PFKFB4 ALDOA MXI1 KDM3A INSIG2 DDIT4 STC2 ANGPTL4 LOX".split()
CYCLE_RE = re.compile(r"^(MKI67|TOP2A|CENP[A-Z]|NUSAP1|TPX2|UBE2C|BIRC5|CCN[AB][12]|CDK1|CDC20|PCNA|MCM[2-7]|TYMS|RRM2|AURK[AB]|KIF\d+[A-Z]?|HIST\d.*|H[1-4]C\d+|H2A[ZXJ]|H2BC\d+|H1-\d|"
                      r"SMC[24]|TUBB|TUBA1B|STMN1|HMGB2|DLGAP5|PRC1|ASPM|BUB1B?|CKS[12]B?|GTSE1|PLK1|E2F\d|CDKN3|MAD2L1|ZWINT|TK1|CDCA\d|NCAPG2?|HJURP|MND1|SPC2[45]|NDC80|ESCO2)$")
MITO_RIBO_RE = re.compile(r"^(MT-|RP[SL]\d|RPLP|MRP[SL])")
G2M = "MKI67 TOP2A CENPF NUSAP1 TPX2 UBE2C BIRC5 CCNB1 CCNB2 CDK1 CDC20 AURKA AURKB PLK1 DLGAP5 ASPM".split(); SPH = "PCNA MCM2 MCM3 MCM4 MCM5 MCM6 MCM7 TYMS RRM2 TK1 E2F1 HELLS UNG GINS2".split()
TF_RNA = ("FOS FOSB JUN JUNB JUND FOSL1 FOSL2 ATF3 BATF HIF1A EPAS1 ARNT BHLHE40 STAT3 STAT1 NFKB1 RELA REL CEBPB CEBPD NFIA NFIB NFIX SOX2 SOX4 SOX6 SOX9 SOX10 SOX11 OLIG1 OLIG2 "
          "ASCL1 MEOX2 PRRX1 TCF7L2 TCF7L1 LEF1 MYT1L ST18 ETV1 RUNX1 RUNX2 TEAD1 EGR1 NFE2L2 BACH1 NFIL3 YAP1 SMAD3 HES6 BCL11B").split()
FAMILIES = {  # motif families on the JASPAR TF name (fullmatch, upper case)
    "AP-1": [r"FOS(\.\d)?", r"FOSB.*", r"FOSL[12].*", r"FOS::JUN.*", r"JUN.*", r"ATF3", r"BATF.*"],
    "CNC-bZIP": [r"NFE2.*", r"BACH[12].*", r"MAF::NFE2", r"MAFG::NFE2L1", r"NFE2L[12].*"],
    "HIF/ARNT": [r"HIF1A", r"EPAS1", r"ARNT.*", r"ARNT::HIF1A"], "BHLHE40/41": [r"BHLHE4[01].*"],
    "NFI": [r"NFI[ABCX](\.\d)?", r"NFIC::TLX1"], "SOX": [r"SOX\d+.*", r"POU2F1::SOX2", r"SRY"],
    "bHLH (OLIG/ASCL/NEUROD)": [r"OLIG[123]", r"ASCL[12].*", r"NEUROD\d.*", r"NEUROG\d.*", r"ATOH\d.*"],
    "STAT": [r"STAT\d.*"], "NF-kB": [r"NFKB[12]", r"REL[AB]?"], "CEBP": [r"CEBP[A-G].*"], "RUNX": [r"RUNX\d.*"], "TEAD": [r"TEAD\d.*"],
    "MEOX/PRRX": [r"MEOX[12]", r"PRRX[12]"], "TCF/LEF": [r"TCF7.*", r"LEF1"], "EGR": [r"EGR\d"], "RFX": [r"RFX\d.*"],
    "neutral": [r"CTCF", r"SP1", r"SP2", r"KLF4", r"ZBTB7A", r"NRF1", r"YY1", r"MAZ", r"ELK1"],
    "CTCF": [r"CTCF", r"CTCFL"], "promoter GC (SP/KLF/NRF1/YY1)": [r"SP1", r"SP2", r"KLF4", r"ZBTB7A", r"NRF1", r"YY1", r"MAZ", r"ELK1"],
}
stages = sys.argv[1].split(",") if len(sys.argv) > 1 else ["de", "nuclei", "xenium"]

def dense(X): return X.toarray() if sp.issparse(X) else np.asarray(X)
def gz(a, genes):
    """per-gene z across the cells of `a` (lognorm X), returns DataFrame cells x genes (only genes present)."""
    gs = [g for g in dict.fromkeys(genes) if g in a.var_names]
    if not gs: return pd.DataFrame(index=a.obs_names)
    X = dense(a[:, gs].X).astype(np.float64); sd = X.std(0); sd[sd == 0] = 1
    return pd.DataFrame((X - X.mean(0)) / sd, index=a.obs_names, columns=gs)
def setscore(a, up, dn=None):
    zu = gz(a, up); s = zu.mean(1)
    if dn is not None: s = s - gz(a, dn).mean(1)
    return s.values
def lognorm_counts(C):
    C = sp.csr_matrix(C, dtype=np.float32); tot = np.asarray(C.sum(1)).ravel(); tot[tot == 0] = 1
    C = sp.diags(1e4 / tot) @ C; C.data = np.log1p(C.data); return C
def load_res(s):
    a = sc.read_h5ad(f"{W}{SAMPLES[s]['res']}/{s}_resolved.h5ad"); a.var_names = a.var["symbol"].astype(str).values if "symbol" in a.var else a.var_names.astype(str); a.var_names_make_unique()
    a.obs["annotation_coarse"] = a.obs["annotation_coarse"].astype(str); a.obs["cell_status"] = a.obs["cell_status"].astype(str); return a
def motif_tf():
    m = ad.read_h5ad(f"{D}/04_live/data/gbm_at10_4a_mapped/at10_4a_mapped_swarm_tool.h5ad", backed="r"); return {str(k): str(v) for k, v in dict(m.uns["chromvar_motif_tf"]).items()}
M2TF = motif_tf(); TFNAMES = set()
for v in M2TF.values():
    for p in v.upper().split("::"): TFNAMES.add(re.sub(r"\.\d+$", "", p))
EXCL = set(IEG) | set(HIF_READOUT) | TFNAMES | set(TIROSH)
def allowed(g): return g not in EXCL and not CYCLE_RE.match(g) and not MITO_RIBO_RE.match(g) and not g.startswith(("LINC", "ENSG")) and "-AS" not in g and not re.match(r"^AC\d|^AL\d|^AP\d", g)
mt = pd.DataFrame({"motif": list(M2TF), "tf": [M2TF[k] for k in M2TF]}); mt["TF_UP"] = mt.tf.str.upper()
for fam, pats in FAMILIES.items(): mt[fam] = mt.TF_UP.apply(lambda x: any(re.fullmatch(p, x) for p in pats))
mt.to_csv(f"{OUT}/motif_tf.csv", index=False); log("motif families:", {f: int(mt[f].sum()) for f in FAMILIES})

# ---------------- stage 1: DE injury vs dev + per-group means (all samples) ----------------
if "de" in stages:
    rng = np.random.default_rng(0)
    for s_ in SAMPLES:
        a = load_res(s_); a = a[(a.obs.cell_status.isin(["Malignant", "TME"])) & (a.obs.annotation_coarse != "Undefined")].copy()
        st = a.obs.annotation_coarse.values; malig = (a.obs.cell_status == "Malignant").values & np.isin(st, MAL)
        g1 = (a.obs["phase"].astype(str).values == "G1") if "phase" in a.obs else np.ones(a.n_obs, bool)
        means = {}
        for g in pd.unique(st[~malig]):
            ii = np.where((~malig) & (st == g))[0]
            if len(ii) >= 20: means[f"TME:{g}"] = np.asarray(a.X[ii].mean(0)).ravel()
        for nm, sts in [("inj", INJ), ("dev_glob", DEV_GLOB), ("acprog", ["AC-progenitor-like"])]:
            ii = np.where(malig & g1 & np.isin(st, sts))[0]
            if len(ii) >= 20: means[nm] = np.asarray(a.X[ii].mean(0)).ravel()
        # per-gene Pearson r with a cycling score (Tirosh S+G2M mean z) across all malignant nuclei
        X = a.X[np.where(malig)[0]]; X = sp.csr_matrix(X) if not sp.issparse(X) else X.tocsr()
        cyc_genes = [g for g in TIROSH if g in a.var_names]; ci = a.var_names.get_indexer(cyc_genes); C = dense(X[:, ci]).astype(np.float64); C = (C - C.mean(0)) / (C.std(0) + 1e-9); c = C.mean(1); c = (c - c.mean()) / c.std()
        n = X.shape[0]; mx = np.asarray(X.mean(0)).ravel(); sx = np.sqrt(np.maximum(np.asarray(X.multiply(X).mean(0)).ravel() - mx ** 2, 1e-12)); cov = np.asarray(X.T @ c).ravel() / n
        means["cyc_r"] = cov / sx
        pd.DataFrame(means, index=a.var_names).astype(np.float32).to_parquet(f"{OUT}/means_{s_}.parquet"); log(s_, "groups", list(means))
        for kind, (inj, dev) in ARMS.items():
            sel = []
            for t in inj + dev:
                ii = np.where(malig & g1 & (st == t))[0]
                if len(ii) > NBAL: ii = rng.choice(ii, NBAL, replace=False)
                sel += list(ii)
            b = a[np.array(sorted(sel))].copy(); b.obs["arm"] = np.where(b.obs.annotation_coarse.isin(inj), "inj", "dev"); n_inj, n_dev = (b.obs.arm == "inj").sum(), (b.obs.arm == "dev").sum()
            log(s_, kind, "G1 balanced nuclei inj", n_inj, "dev", n_dev)
            if n_inj >= 100 and n_dev >= 100:
                sc.tl.rank_genes_groups(b, "arm", groups=["inj"], reference="dev", method="wilcoxon", pts=True)
                r = b.uns["rank_genes_groups"]; de = pd.DataFrame({"gene": r["names"]["inj"], "z": r["scores"]["inj"], "lfc": r["logfoldchanges"]["inj"], "padj": r["pvals_adj"]["inj"]})
                pts = r["pts"]; de["pct_inj"] = pts["inj"].reindex(de.gene).values; de["pct_dev"] = pts["dev"].reindex(de.gene).values if "dev" in pts.columns else np.nan
                de.to_parquet(f"{OUT}/de_{kind}_{s_}.parquet"); log(s_, kind, "DE done", de.shape)
            elif os.path.exists(f"{OUT}/de_{kind}_{s_}.parquet"): os.remove(f"{OUT}/de_{kind}_{s_}.parquet")
            del b
        for old in [f"{OUT}/de_{s_}.parquet"]:
            if os.path.exists(old): os.remove(old)
        del a, X

# ---------------- gene sets ----------------
DEs = {k: {s_: pd.read_parquet(f"{OUT}/de_{k}_{s_}.parquet").set_index("gene") for s_ in SAMPLES if os.path.exists(f"{OUT}/de_{k}_{s_}.parquet")} for k in ARMS}
MEANS = {s_: pd.read_parquet(f"{OUT}/means_{s_}.parquet") for s_ in SAMPLES}
def make_sets(kind, sources, n=50, panel=None, tme_filter=True, min_frac=1.0):
    D_ = DEs[kind]; genes = D_[sources[0]].index
    for x in sources[1:]: genes = genes.intersection(D_[x].index)
    z = pd.concat({x: D_[x].loc[genes, "z"] for x in sources}, axis=1); lfc = pd.concat({x: D_[x].loc[genes, "lfc"] for x in sources}, axis=1)
    cyc = pd.concat({x: MEANS[x].reindex(genes)["cyc_r"] for x in sources}, axis=1).max(1)
    ok = pd.Series([allowed(g) for g in genes], index=genes) & (cyc < 0.1)
    if panel is not None: ok &= genes.isin(panel)
    p_inj = pd.concat({x: D_[x].loc[genes, "pct_inj"] for x in sources}, axis=1).mean(1); p_dev = pd.concat({x: D_[x].loc[genes, "pct_dev"] for x in sources}, axis=1).mean(1)
    up = ok & ((lfc > 0.25).mean(1) >= min_frac - 1e-9) & (p_inj >= 0.10); dn = ok & ((lfc < -0.25).mean(1) >= min_frac - 1e-9) & (p_dev >= 0.10)   # detected in >= 10% of the arm's nuclei
    if tme_filter:
        tme = pd.concat({x: MEANS[x].reindex(genes)[[c for c in MEANS[x].columns if c.startswith("TME:")]].max(1) for x in sources}, axis=1).mean(1)
        m_inj = pd.concat({x: MEANS[x].reindex(genes)["inj"] for x in sources}, axis=1).mean(1)
        m_dev = pd.concat({x: MEANS[x].reindex(genes)["dev_glob" if kind == "glob" else "acprog"] for x in sources}, axis=1).mean(1)
        up &= m_inj >= 1.5 * tme; dn &= m_dev >= 1.5 * tme
    zm = z.mean(1); return list(zm[up & (zm > 0)].nlargest(n).index), list(zm[dn & (zm < 0)].nsmallest(n).index)
SRC = {k: list(DEs[k]) for k in ARMS}; log("DE sources (>=100 G1 nuclei per arm):", SRC)
panel = set(map(str, ad.read_h5ad(XENIUM["FO-1"], backed="r").var_names))
SETS = {}
for k in ARMS:
    SETS[f"ALL_{k}"] = dict(zip(["up", "dn"], make_sets(k, SRC[k]))); SETS[f"LOSO_{k}"] = {}
    for x in SAMPLES: SETS[f"LOSO_{k}"][x] = dict(zip(["up", "dn"], make_sets(k, [y for y in SRC[k] if y != x])))
    SETS[f"PANEL_{k}"] = dict(zip(["up", "dn"], make_sets(k, SRC[k], n=15, panel=panel, tme_filter=False, min_frac=2 / 3)))
    log(k, "ALL up:", SETS[f"ALL_{k}"]["up"][:30]); log(k, "ALL dn:", SETS[f"ALL_{k}"]["dn"][:30]); log(k, "PANEL:", SETS[f"PANEL_{k}"])
    for x in SAMPLES: log(k, x, "LOSO sizes", len(SETS[f"LOSO_{k}"][x]["up"]), len(SETS[f"LOSO_{k}"][x]["dn"]), "| overlap with ALL: up", len(set(SETS[f"LOSO_{k}"][x]["up"]) & set(SETS[f"ALL_{k}"]["up"])), "dn", len(set(SETS[f"LOSO_{k}"][x]["dn"]) & set(SETS[f"ALL_{k}"]["dn"])))
SETS["PAPER"] = {"up": PAPER_INJ, "dn": PAPER_DEV}; SETS["PAPER_AC"] = {"up": PAPER_INJ, "dn": PAPER_AC}; SETS["PROGRAMS"] = PROGRAMS
json.dump(SETS, open(f"{OUT}/gene_sets.json", "w"), indent=1)

def ulm(Y, Wt):
    """decoupler-style ULM: per cell, t of slope of y ~ w over all genes (Y cells x G dense, Wt G x T)."""
    n = Y.shape[1]; Xc = Wt - Wt.mean(0); Yc = Y - Y.mean(1, keepdims=True); sxx = (Xc ** 2).sum(0)
    b = (Yc @ Xc) / sxx; ssr = (Yc ** 2).sum(1, keepdims=True) - b ** 2 * sxx; se = np.sqrt(np.maximum(ssr, 1e-12) / (n - 2) / sxx); return b / se

# ---------------- stage 2: per-sample nuclei, chromatin, regulons, mapping, spots ----------------
if "nuclei" in stages:
    for s, P in SAMPLES.items():
        a = load_res(s); mal = a[(a.obs.cell_status == "Malignant") & a.obs.annotation_coarse.isin(MAL)].copy(); tme_n = int((a.obs.cell_status == "TME").sum()); del a
        obs = mal.obs; nuc = pd.DataFrame(index=mal.obs_names); nuc["state"] = obs.annotation_coarse.values
        for c in ["annotation_granular", "neftel", "nCount_RNA", "nFeature_RNA", "atac_nFrags", "atac_TSSEnrichment", "mt_frac", "phase", "CNV_signal_mean",
                  "atac_NucleosomeRatio", "atac_PromoterRatio", "atac_ReadsInPeaks", "atac_ReadsInPromoter", "atac_ReadsInTSS", "nCount_peaks"]:
            if c in obs: nuc[c] = obs[c].values
        if {"atac_ReadsInPeaks", "atac_nFrags"} <= set(obs.columns): nuc["atac_FRiP"] = obs.atac_ReadsInPeaks.astype(float).values / np.maximum(obs.atac_nFrags.astype(float).values, 1)
        if {"atac_ReadsInTSS", "atac_nFrags"} <= set(obs.columns): nuc["atac_TSSfrac"] = obs.atac_ReadsInTSS.astype(float).values / np.maximum(obs.atac_nFrags.astype(float).values, 1)
        L, U, LA = SETS["LOSO_glob"][s], SETS["ALL_glob"], SETS["LOSO_ac"][s]
        nuc["A_RNA"] = setscore(mal, L["up"], L["dn"]); nuc["A_RNA_up"] = setscore(mal, L["up"]); nuc["A_RNA_dn"] = setscore(mal, L["dn"])
        nuc["A_AC"] = setscore(mal, LA["up"], LA["dn"]); nuc["A_AC_up"] = setscore(mal, LA["up"]); nuc["A_AC_dn"] = setscore(mal, LA["dn"])
        nuc["A_ALL"] = setscore(mal, U["up"], U["dn"]); nuc["A_paper"] = setscore(mal, PAPER_INJ, PAPER_DEV); nuc["A_paper_AC"] = setscore(mal, PAPER_INJ, PAPER_AC)
        nuc["A_panel"] = setscore(mal, SETS["PANEL_glob"]["up"], SETS["PANEL_glob"]["dn"]); nuc["A_panel_AC"] = setscore(mal, SETS["PANEL_ac"]["up"], SETS["PANEL_ac"]["dn"])
        for k, gs in PROGRAMS.items(): nuc[f"prog_{k}"] = setscore(mal, gs)
        nuc["prog_hif_readout"] = setscore(mal, HIF_READOUT); nuc["prog_ieg"] = setscore(mal, IEG); nuc["prog_G2M"] = setscore(mal, G2M); nuc["prog_S"] = setscore(mal, SPH)
        rna = gz(mal, [g for g in TF_RNA + HIF_READOUT + PAPER_DEV + PAPER_INJ + ["HSPA1B", "MKI67"] if g in mal.var_names])
        raw = pd.DataFrame(dense(mal[:, list(rna.columns)].X), index=mal.obs_names, columns=[f"rna_{g}" for g in rna.columns]); nuc = nuc.join(raw)
        # label-free structure
        cyc_r = MEANS[s]["cyc_r"].reindex(mal.var_names).fillna(0).values; okg = np.array([allowed(g) for g in mal.var_names]) & (cyc_r < 0.1); b = mal[:, okg].copy(); sc.pp.highly_variable_genes(b, n_top_genes=2000, flavor="seurat"); b = b[:, b.var.highly_variable].copy()
        sc.pp.scale(b, max_value=10); sc.tl.pca(b, n_comps=30, random_state=0); sc.pp.neighbors(b, n_neighbors=15, use_rep="X_pca", random_state=0); sc.tl.umap(b, random_state=0)
        sc.tl.diffmap(b, n_comps=10); b.uns["iroot"] = int(np.argmin(nuc["A_RNA"].values)); sc.tl.dpt(b)
        for k in range(10): nuc[f"PC{k + 1}"] = b.obsm["X_pca"][:, k]
        for k in range(1, 6): nuc[f"DC{k}"] = b.obsm["X_diffmap"][:, k]
        nuc["dpt"] = np.where(np.isfinite(b.obs["dpt_pseudotime"].values), b.obs["dpt_pseudotime"].values, np.nan); nuc["umap1"], nuc["umap2"] = b.obsm["X_umap"][:, 0], b.obsm["X_umap"][:, 1]
        hvg = list(b.var_names); del b
        acl = nuc.state.isin(["AC-progenitor-like"] + INJ).values
        log(s, f"malignant {mal.n_obs} (TME {tme_n}) | Spearman A_RNA vs A_paper {spearmanr(nuc.A_RNA, nuc.A_paper)[0]:.2f}, vs dpt {spearmanr(nuc.A_RNA, nuc.dpt, nan_policy='omit')[0]:.2f}, "
               f"vs PC1 {spearmanr(nuc.A_RNA, nuc.PC1)[0]:.2f}, vs G2M {spearmanr(nuc.A_RNA, nuc.prog_G2M)[0]:.2f} | AC lineage: A_AC vs A_paper_AC {spearmanr(nuc.A_AC[acl], nuc.A_paper_AC[acl])[0]:.2f}")
        # chromatin
        cv = pd.read_csv(f"{W}{P['cv']}/{s}_chromvar_scores.csv", index_col=0); cv = cv.reindex(nuc.index); log(s, "chromVAR", cv.shape, "missing nuclei", int(cv.isna().all(1).sum()))
        cv.astype(np.float32).to_parquet(f"{OUT}/chromvar_{s}.parquet")
        Zall = (cv - cv.mean()) / cv.std(); rowmean = Zall.mean(1); nuc["motif_all_mean"] = rowmean.values   # per-nucleus mean z over all 720 motifs (global shift)
        for fam in FAMILIES:
            cols = [m for m in mt.motif[mt[fam]] if m in cv.columns]; nuc[f"motif_{fam}"] = Zall[cols].mean(1).values; nuc[f"motifrel_{fam}"] = (Zall[cols].sub(rowmean, axis=0)).mean(1).values
        # regulons (GRNBoost2 network of the site), TFs of interest
        net = pd.read_csv(f"{G}/{P['grn']}"); net.columns = ["source", "target", "weight"][: len(net.columns)] + list(net.columns[3:]); net = net[net.source.isin(TF_RNA)]
        net = net.sort_values("weight", ascending=False).groupby("source").head(200); net["w"] = net.weight / net.groupby("source").weight.transform("max")
        tg = [g for g in pd.unique(net.target) if g in mal.var_names]; tfs = sorted(net.source.unique()); Wt = np.zeros((len(tg), len(tfs))); gi = {g: i for i, g in enumerate(tg)}; ti = {t: j for j, t in enumerate(tfs)}
        for r in net.itertuples():
            if r.target in gi: Wt[gi[r.target], ti[r.source]] = r.w
        Y = dense(mal[:, tg].X).astype(np.float64); reg = pd.DataFrame(ulm(Y, Wt), index=nuc.index, columns=tfs); reg.astype(np.float32).to_parquet(f"{OUT}/regulon_{s}.parquet"); del Y
        log(s, "regulons", reg.shape)
        # mapping + Visium
        mp = ad.read_h5ad(f"{W}{P['map']}/{s}_mapping.h5ad"); Mfull = np.asarray(mp.X, np.float32); nuc_map = pd.Index(mp.obs_names.astype(str)); spots = pd.Index(mp.var_names.astype(str))
        dd = ad.read_h5ad(f"{D}/04_live/data/gbm_{s}_dissociated/{s}_dissociated_swarm_tool.h5ad"); dd.var_names = dd.var["symbol"].astype(str).values if "symbol" in dd.var else dd.var_names.astype(str); dd.var_names_make_unique()
        orig_spots = pd.Index(dd.obs_names.astype(str)); dd = dd[spots].copy(); xy = np.asarray(dd.obsm["spatial"], float); pitch = float(np.median(cKDTree(xy).query(xy, k=2)[0][:, 1])); tree = cKDTree(xy)
        st = ad.AnnData(X=lognorm_counts(dd.layers["counts"]), obs=pd.DataFrame(index=spots), var=pd.DataFrame(index=dd.var_names))
        spt = pd.DataFrame(index=spots); spt["x"], spt["y"] = xy[:, 0], xy[:, 1]; spt["nUMI"] = np.asarray(dd.layers["counts"].sum(1)).ravel()
        spt["A_RNA"] = setscore(st, L["up"], L["dn"]); spt["A_RNA_up"] = setscore(st, L["up"]); spt["A_RNA_dn"] = setscore(st, L["dn"]); spt["A_paper"] = setscore(st, PAPER_INJ, PAPER_DEV)
        spt["A_AC"] = setscore(st, LA["up"], LA["dn"]); spt["A_AC_up"] = setscore(st, LA["up"]); spt["A_AC_dn"] = setscore(st, LA["dn"]); spt["A_paper_AC"] = setscore(st, PAPER_INJ, PAPER_AC)
        for k, gs in PROGRAMS.items(): spt[f"prog_{k}"] = setscore(st, gs)
        spt["prog_hif_readout"] = setscore(st, HIF_READOUT); spt["prog_ieg"] = setscore(st, IEG)
        nn = np.array([len(x) for x in tree.query_ball_point(xy, 1.2 * pitch)]) - 1; edge = nn < 6; spt["edge"] = edge; spt["d_edge"] = cKDTree(xy[edge]).query(xy)[0] / pitch
        hot = spt.prog_hif_readout.values >= np.quantile(spt.prog_hif_readout.values, .9); spt["hot_hif"] = hot; spt["d_hot"] = cKDTree(xy[hot]).query(xy)[0] / pitch
        if "histopath_overlap" in dd.obsm:
            ho = dd.obsm["histopath_overlap"].reindex(spots)
            for c in ho.columns: spt[f"ivy_{c}"] = ho[c].values
            zone = (ho[[c for c in ["Necrosis", "Perinecrotic zone", "Pseudopalisading cells around necrosis"] if c in ho.columns]].max(1) >= .5).values
            spt["zone"] = zone; spt["d_zone"] = cKDTree(xy[zone]).query(xy)[0] / pitch if zone.any() else np.nan
        if s == "at10_4a":
            pt = ad.read_h5ad(f"{D}/03_job_data/gbm_measured_scores/at10_4a/at10_4a_dissociated_swarm_tool_patched.h5ad", backed="r"); h = pd.Series(np.asarray(pt.obsm["pathway_activity_score_mlm"]["Hypoxia"]), index=pt.obs_names.astype(str)).reindex(spots).values
            spt["progeny_hypoxia"] = h; spt["hot_progeny"] = h >= np.nanquantile(h, .9); spt["d_hot_progeny"] = cKDTree(xy[spt.hot_progeny.values]).query(xy)[0] / pitch
            spt["upper_hotspot"] = pd.Series(np.load("/path/to/SWARM/use_cases/gbm/analysis/results/30_upper_hotspot_mask.npy"), index=orig_spots).reindex(spots).fillna(False).astype(bool).values  # mask of script 30 (live-file spot order)
        C = dd.obsm["c2l_coarse_abundance"].reindex(spots).drop(columns=["unmapped"], errors="ignore")
        for c in C.columns: spt[f"c2l_{c}"] = C[c].values
        mu = nuc.groupby("state").A_RNA.mean(); ms = [c for c in C.columns if c in mu.index and c != "Proliferative"]
        spt["c2l_axis"] = (C[ms] * mu[ms]).sum(1).values / np.maximum(C[ms].sum(1).values, 1e-9)
        mua = nuc[nuc.state.isin(["AC-progenitor-like"] + INJ)].groupby("state").A_AC.mean(); msa = [c for c in C.columns if c in mua.index]
        spt["c2l_axis_AC"] = (C[msa] * mua[msa]).sum(1).values / np.maximum(C[msa].sum(1).values, 1e-9); spt["c2l_malignant_frac"] = C[[c for c in C.columns if c in MAL]].sum(1).values / np.maximum(C.sum(1).values, 1e-9)
        spt["c2l_injury_frac"] = C[[c for c in INJ if c in C.columns]].sum(1).values / np.maximum(C[[c for c in MAL if c in C.columns]].sum(1).values, 1e-9)
        # Tangram: malignant nuclei rows, mapped mean axis per spot, expected distances per nucleus
        rows = nuc_map.get_indexer(nuc.index); assert (rows >= 0).all(), "nuclei missing in mapping"; Mm = Mfull[rows]; den = Mm.sum(0)
        for c in ["A_RNA", "A_AC", "motif_AP-1", "motif_HIF/ARNT", "motif_NFI", "motif_SOX"]:
            spt[f"tg_{c}"] = (Mm.T @ np.nan_to_num(nuc[c].values)) / np.maximum(den, 1e-9)
        spt["tg_malignant_mass"] = den
        for c in ["d_hot", "d_zone", "d_edge", "d_hot_progeny"]:
            if c in spt and spt[c].notna().all(): nuc[f"tg_{c}"] = Mm @ spt[c].values
        for c in [c for c in spt.columns if c.startswith("ivy_")]: nuc[f"tg_{c}"] = Mm @ spt[c].values
        ent = -(np.where(Mm > 0, Mm * np.log(np.where(Mm > 0, Mm, 1)), 0)).sum(1); nuc["tg_eff_spots"] = np.exp(ent); spt["pitch"] = pitch
        # spatially realistic null for rho(expected distance to the hotspot, AP-1): 300 random compact regions with as many spots as the hotspot
        hot_ref = spt.hot_progeny.values if "hot_progeny" in spt else spt.hot_hif.values; nh = int(hot_ref.sum()); rr = np.random.default_rng(0); cents = rr.choice(len(xy), 300, replace=False)
        Dn = np.zeros((len(xy), len(cents)), np.float32)
        for k, c0 in enumerate(cents):
            msk = np.zeros(len(xy), bool); msk[tree.query(xy[c0], k=nh)[1]] = True; Dn[:, k] = cKDTree(xy[msk]).query(xy)[0] / pitch
        Dnuc = Mm @ Dn; rows_null = []
        for t in ["AC-progenitor-like"] + INJ:
            ii = np.where(nuc.state.values == t)[0]
            if len(ii) < 50: continue
            ap1 = nuc["motif_AP-1"].values[ii]; axv = nuc["A_AC"].values[ii]; Ax = np.column_stack([np.ones(len(ii)), rankdata(axv)])
            res = lambda v: rankdata(v) - Ax @ np.linalg.lstsq(Ax, rankdata(v), rcond=None)[0]; ra = res(ap1)
            for k in range(Dn.shape[1]):
                dk = Dnuc[ii, k]; rows_null.append(dict(state=t, region=k, rho=spearmanr(dk, ap1)[0], rho_axis=spearmanr(dk, axv)[0], partial_given_axis=np.corrcoef(res(dk), ra)[0, 1]))
        pd.DataFrame(rows_null).to_parquet(f"{OUT}/ap1_region_null_{s}.parquet"); log(s, "region null", len(rows_null), "rows; hotspot spots", nh)
        nuc.to_parquet(f"{OUT}/nuclei_{s}.parquet"); spt.to_parquet(f"{OUT}/spots_{s}.parquet"); json.dump({"hvg": hvg}, open(f"{OUT}/hvg_{s}.json", "w"))
        log(s, "saved nuclei", nuc.shape, "spots", spt.shape); del mal, Mfull, Mm, dd, st

# ---------------- stage 3: Xenium ----------------
if "xenium" in stages:
    up, dn = SETS["PANEL_glob"]["up"], SETS["PANEL_glob"]["dn"]; upa, dna = SETS["PANEL_ac"]["up"], SETS["PANEL_ac"]["dn"]
    for sec, f in XENIUM.items():
        x = sc.read_h5ad(f); x.var_names = x.var_names.astype(str); X = x.X
        isint = bool(np.allclose(X.data[:100000] if sp.issparse(X) else np.asarray(X)[:1000], np.round(X.data[:100000] if sp.issparse(X) else np.asarray(X)[:1000])))
        x.X = lognorm_counts(X) if isint else sp.csr_matrix(X); log(sec, x.shape, "raw counts" if isint else "already normalised")
        xt = pd.DataFrame(index=x.obs_names.astype(str)); xt["x"], xt["y"] = np.asarray(x.obsm["spatial"])[:, 0], np.asarray(x.obsm["spatial"])[:, 1]
        for c in ["predicted_cell_type", "total_counts", "transcript_counts", "cell_area", "nucleus_area", "region"]:
            if c in x.obs: xt[c] = x.obs[c].values
        xt["A_panel"] = setscore(x, up, dn); xt["A_panel_up"] = setscore(x, up); xt["A_panel_dn"] = setscore(x, dn)
        xt["A_panel_AC"] = setscore(x, upa, dna); xt["A_panel_AC_up"] = setscore(x, upa); xt["A_panel_AC_dn"] = setscore(x, dna)
        pac = [g for g in PAPER_AC if g in x.var_names]; xt["A_paper_AC"] = setscore(x, [g for g in PAPER_INJ if g in x.var_names], pac)
        pi, pdv = [g for g in PAPER_INJ if g in x.var_names], [g for g in PAPER_DEV if g in x.var_names]; xt["A_paper"] = setscore(x, pi, pdv)
        hyp = [g for g in PROGRAMS["hypoxia_paper"] + HIF_READOUT if g in x.var_names]; xt["hypoxia_panel"] = setscore(x, hyp)
        gl = [g for g in PROGRAMS["gliosis_noHIF"] if g in x.var_names]; xt["gliosis_noHIF_panel"] = setscore(x, gl) if gl else np.nan
        for g in sorted(set(up + dn + upa + dna + pi + pdv + hyp + ["ATF3", "SOX2", "OLIG2", "STAT3", "MKI67"]) & set(x.var_names)): xt[f"rna_{g}"] = dense(x[:, g].X).ravel()
        xt.to_parquet(f"{OUT}/xenium_{sec}.parquet"); log(sec, "saved", xt.shape, "| genes up", up, "dn", dn, "| AC up", upa, "dn", dna, "| paper inj", pi, "dev", pdv, "| hypoxia", hyp, "| gliosis", gl)
log("done")
