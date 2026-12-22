"""Build the SPONGE-format ceRNA network of the TCGA-GBM run 1 (104: miRTarBase+TargetScan prior) for the pipeline.
Input : results/104_sponge_tcga_gbm/sponge_tcga_gbm_interactionNetwork_fdr05.csv.gz (geneA,geneB = HGNC symbols; df,cor,pcor,mscor,p.val,p.adj from SPONGE)
Symbol -> Ensembl: the dataset's gene table (var of the dissociated at10_4a tool h5ad: ensembl_id, symbol; symbols with >1 Ensembl id are resolved via SPONGEdb ds79 symbol/ensg pairs, else dropped) .
Output: <outdir>/sponge_tcga_gbm_interactionNetwork.csv  geneA,geneB,df,cor,pcor,mscor,p.val,p.adj (Ensembl ids; FDR<0.05 edges, ALL mscor; pipeline cut via --mscor)
        <outdir>/sponge_tcga_gbm_networkAnalysis.csv      gene,degree,eigenvector,betweenness,page_rank (graph at mscor>=MSCOR, FDR<0.05)
Usage: 106_build_tcga_gbm_network.py <outdir> [mscor=0.1]    Log: results/106_build_tcga_gbm_network.log"""
import sys, os
import pandas as pd, anndata as ad, igraph as ig
out = sys.argv[1]; MS = float(sys.argv[2]) if len(sys.argv) > 2 else 0.1; os.makedirs(out, exist_ok=True)
R = "/path/to/SWARM/use_cases/gbm/analysis/results"
H = "/path/to/swarm_data/03_job_data/gbm_at10_4a_combi/results/swarm_outputs/at10_4a_dissociated/at10_4a_dissociated_swarm_tool.h5ad"
e = pd.read_csv(f"{R}/104_sponge_tcga_gbm/sponge_tcga_gbm_interactionNetwork_fdr05.csv.gz"); print("edges FDR<0.05:", len(e), "| columns:", list(e.columns))
var = ad.read_h5ad(H, backed="r").var[["ensembl_id", "symbol"]].astype(str).drop_duplicates()
nu = var.groupby("symbol").ensembl_id.nunique(); uniq = var[var.symbol.isin(nu[nu == 1].index)].set_index("symbol").ensembl_id.to_dict()
db = pd.read_csv("/path/to/swarm_data/01_raw_data/human_brain_glioblastoma/spongedb_lgg_idhwt/sponge_ds79.csv.gz", usecols=["g1_ensg", "g1", "g2_ensg", "g2"])
dbm = dict(zip(db.g1, db.g1_ensg)); dbm.update(zip(db.g2, db.g2_ensg))
mp = {}; amb = 0
for s in set(e.geneA) | set(e.geneB):
    if s in uniq: mp[s] = uniq[s]
    elif s in dbm and (s not in nu.index or dbm[s] in set(var[var.symbol == s].ensembl_id)): mp[s] = dbm[s]
    else: amb += 1
vc = pd.Series(mp).value_counts(); clash = {k_: v for k_, v in mp.items() if vc[v] > 1}
print("symbols sharing one Ensembl id (alias duplicates, dropped):", sorted(clash))
mp = {k_: v for k_, v in mp.items() if k_ not in clash}; amb += len(clash)
print("symbols in network:", len(set(e.geneA) | set(e.geneB)), "| mapped:", len(mp), "| unmapped/ambiguous (edges dropped):", amb)
e["geneA"], e["geneB"] = e.geneA.map(mp), e.geneB.map(mp); n0 = len(e); e = e.dropna(subset=["geneA", "geneB"]); e = e[e.geneA != e.geneB]
print("edges kept:", len(e), "of", n0)
assert len(set(mp.values())) == len(mp), "two symbols map to one Ensembl id"
e[["geneA", "geneB", "df", "cor", "pcor", "mscor", "p.val", "p.adj"]].to_csv(f"{out}/sponge_tcga_gbm_interactionNetwork.csv", index=False)
k = e[e.mscor >= MS]; g = ig.Graph.TupleList(k[["geneA", "geneB"]].itertuples(index=False), directed=False)
ana = pd.DataFrame(dict(gene=g.vs["name"], degree=g.degree(), eigenvector=g.eigenvector_centrality(scale=True), betweenness=g.betweenness(), page_rank=g.pagerank()))
ana.to_csv(f"{out}/sponge_tcga_gbm_networkAnalysis.csv", index=False)
print(f"mscor>={MS}: {len(k)} edges, {g.vcount()} genes, {len(g.components())} components, largest {max(g.components().sizes())}")
s = {v: k_ for k_, v in mp.items()}; print(ana.assign(symbol=ana.gene.map(s)).sort_values("degree", ascending=False).head(10)[["symbol", "degree"]].to_string(index=False))
