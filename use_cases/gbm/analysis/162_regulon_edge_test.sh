#!/usr/bin/env bash
# [162: ATAC GRN edge test of the top GRNBoost2 targets of chosen TFs, at10_4a]
# Why: the pipeline's edge test (161) only graded the TF -> target edges that fell into GO-term seed sets,
# so most edges of the regulons we discuss were never tested. Here the seeds are the top 50 targets
# (by GRNBoost2 weight) of each TF below, in the six annotation_coarse groups of the use case.
#
# Pipeline equivalent: params_gbm_at10_4a.yml + the edge-test options of SWARM-Nextflow:
#   grn_test_tfs "<TFS>", grn_test_top_n 50, grn_test_mode "only", grn_test_groups "<GROUPS>",
#   grn_footprint_scope "edge_test" (local footprinting only for the tested TFs' motifs at their targets: the full
#   footprinting of all enriched motifs took ~38 h per group here; Bonferroni still over all candidate motifs).
# TFs: SPI1 has no motif in the run's JASPAR set (all its edges would be gray), so the Myeloid control is CEBPB
# (MA0466.4; SPIB/SPIC have motifs but no edges in grn_at10_grnboost2.csv). BATF has no edges in the GRN.
# This script runs only the steps that network_edges.csv of these TFs x groups needs, with the pipeline's own
# scripts (SWARM-Nextflow/bin of this checkout) and the modules' arguments, in the pipeline's multiome image:
#   make_grn_test_edges.py                                   (MAKE_GRN_TEST_EDGES)
#   per group: make_grn_seeds.py -> get_prior_grn.py -> peak_gene_links.R -> grn_statistics.R
#              -> local_footprinting.R -> network_assembly.R  (MAKE_GRN_SEEDS ... GRN_NETWORK_ASSEMBLY)
# Steps left out, and why:
#   - preprocess_multiome.R, resolve_genes.R, add_motifs.R: their result is reused. The FOOTPRINTING RDS of the
#     GBM run is the ADD_MOTIFS object (RNA: normalised, symbols; peaks:
#     JASPAR motifs, annotation, fragments; 12050 nuclei, all groups) plus the Tn5 footprints, which the GRN steps
#     do not read. Since then preprocess_multiome.R only gained --min_genes, which acts with --filter, off for
#     at10_4a. So the raw multiome .rds is not needed.
#   - select_grn_contexts.py: with grn_test_mode 'only' and grn_test_groups it just lists the six groups (no GO
#     terms, no DE); the groups are given directly below. All six exist in annotation_coarse.
#   - The GO/DE branch (GET_GO_MODULE, DE, g:Profiler): no GO contexts in 'only' mode.
#   Kept: grn_statistics.R (peak and motif statistics that network_assembly.R grades on) and local_footprinting.R
#   (the footprint evidence of the grades); without them the grades would not be the pipeline's.
# Not done on purpose: subsetting the object to the six groups. The cluster tests compare a group with all other
# nuclei, so a subset would change the statistics.
# The prior is CollecTRI from OmniPath (collectri_path unset, as in the GBM run) plus the tested edges.
#
# Inputs (read-only copies):
#   01_raw_data/human_brain_glioblastoma/at10_4a_inputs/atac_fragments.tsv.gz(.tbi)
#   01_raw_data/human_brain_glioblastoma/grn_at10/grn_at10_grnboost2.csv
#   /path/to/igenomes/Homo_sapiens/GATK/GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta(.fai)
#   + the FOOTPRINTING RDS (see above)
# Outputs:
#   intermediates  <DATA>/local_runs/162_regulon_edge_test/work_run_vN/<group>/ (resumable: finished steps are
#                  skipped; linked.rds and grn_statistics.rds, ~3 GB each, are deleted once the next step has its
#                  output, KEEP_RDS=1 keeps them)
#   results        results/regulon_edge_test/run_vN/ (never overwritten, next free N): at10_4a_grn_test_edges.csv
#                  and per group <group>/{seeds,gene_map,prior_grn,network_edges,motif_stats,peak_stats}.csv,
#                  graphs/*.json, links_distr.png; logs/
# Memory: every container is capped at MEM (default 20g, no swap beyond it); a step
# that needs more stops with exit 137 instead of exhausting the machine's memory. The object is ~7.2 GB in R. Groups run one
# after another; parallel R workers (grn_statistics --workers, local_footprinting --max_cores) are forks of the
# object, so CPUS is kept low: if a step hits 137, lower CPUS first, then raise MEM (and Docker's memory).
# Run (from anywhere):
#   bash use_cases/gbm/analysis/162_regulon_edge_test.sh            # CPUS=3, MEM=20g by default
#   CPUS=2 MEM=22g bash use_cases/gbm/analysis/162_regulon_edge_test.sh
# Continue a run (finished steps in work/ are skipped) with other groups or another order, writing into the same
# results folder:
#   RUN_DIR=run_v1 EDGE_TEST_GROUPS="Myeloid|Neurons (Exc)" bash use_cases/gbm/analysis/162_regulon_edge_test.sh
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BIN="/path/to/SWARM-Nextflow/bin"
DATA="/path/to/swarm_data"
IMAGE="ghcr.io/annikafomm/swarm_nextflow/multiome:main"
CPUS="${CPUS:-3}"
MEM="${MEM:-20g}"
# Forked workers of the motif background in grn_statistics.R; each fork grows past the shared object, and with
# 2-3 of them a worker was killed at the memory cap (Myeloid, Neurons (Exc)). 1 = sequential, no fork.
STATS_WORKERS="${STATS_WORKERS:-1}"
KEEP_RDS="${KEEP_RDS:-0}"

SAMPLE="at10_4a"
RAW="$DATA/01_raw_data/human_brain_glioblastoma"
MOTIF_RDS="/path/to/nextflow_work/7d/fb539c5153d397dac2db3e8f5fafe2/at10_4a_footprinting_dissociated.rds"
FRAGMENTS="$RAW/at10_4a_inputs/atac_fragments.tsv.gz"
GRN="$RAW/grn_at10/grn_at10_grnboost2.csv"
FASTA="/path/to/igenomes/Homo_sapiens/GATK/GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta"

# Edge-test options (pipeline params grn_test_*)
TFS="FOSL2,FOSL1,FOS,JUN,JUNB,JUND,ATF3,BATF,EPAS1,HIF1A,NFIA,NFIB,SOX2,OLIG2,ASCL1,CEBPB,NEUROD1,CTCF"
TOP_N=50
GROUPS_LIST=("Hypoxic" "Myeloid" "Neurons (Exc)" "Gliosis-like" "AC-gliosis-like" "AC-progenitor-like")
# EDGE_TEST_GROUPS="a|b|c" overrides the list and its order (labels contain spaces, so '|' separates them)
if [ -n "${EDGE_TEST_GROUPS:-}" ]; then IFS="|" read -r -a GROUPS_LIST <<< "$EDGE_TEST_GROUPS"; fi

# Sample sheet / params_gbm_at10_4a.yml values used by the modules
IDENT="annotation_coarse"; PEAK_ASSAY="peaks"; RNA_ASSAY="RNA"; ORGANISM="Homo sapiens"; TAXID=9606
LINK_DISTANCE=150000; FOOTPRINT_BG=100

for f in "$MOTIF_RDS" "$FRAGMENTS" "$FRAGMENTS.tbi" "$GRN" "$FASTA" "$FASTA.fai"; do
  [ -s "$f" ] || { echo "Missing input: $f (run the rsync step first)" >&2; exit 1; }
done

if [ -n "${RUN_DIR:-}" ]; then
  OUT="$HERE/results/regulon_edge_test/$RUN_DIR"
  [ -d "$OUT" ] || { echo "RUN_DIR $OUT does not exist" >&2; exit 1; }
else
  n=1; while [ -e "$HERE/results/regulon_edge_test/run_v$n" ]; do n=$((n + 1)); done
  OUT="$HERE/results/regulon_edge_test/run_v$n"
fi
mkdir -p "$OUT/logs"
# One work folder per run, so a run with other TFs never resumes from another run's intermediates
WORK="$DATA/local_runs/162_regulon_edge_test/work_$(basename "$OUT")"
mkdir -p "$WORK"
echo "work: $WORK"; echo "results: $OUT"; echo "per-container limits: $CPUS CPUs, $MEM memory"

# One step in the container: dk <log name> <command...>; the SWARM-Nextflow/bin scripts of this checkout are used
dk() {
  local log="$1"; shift
  docker run --rm --cpus "$CPUS" --memory "$MEM" --memory-swap "$MEM" -u "$(id -u):$(id -g)" \
    -e HOME=/tmp -e XDG_CACHE_HOME=/tmp/.cache \
    -e PATH="$BIN:/opt/conda/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin" \
    -v "$HERE:$HERE" -v "$BIN:$BIN:ro" -v "$DATA:$DATA" -v "$(dirname "$MOTIF_RDS"):$(dirname "$MOTIF_RDS"):ro" -v "$(dirname "$FASTA"):$(dirname "$FASTA"):ro" -w "$PWD" "$IMAGE" "$@" 2>&1 | tee "$OUT/logs/$log.log"
  local rc="${PIPESTATUS[0]}"
  [ "$rc" -eq 137 ] && echo "Step $log was killed at the $MEM memory cap (exit 137): lower CPUS or raise MEM." >&2
  return "$rc"
}

# --- MAKE_GRN_TEST_EDGES (once per sample) ------------------------------------------------------------------
cd "$WORK"
[ -s "${SAMPLE}_grn_test_edges.csv" ] && [ -n "${RUN_DIR:-}" ] || dk 01_make_grn_test_edges make_grn_test_edges.py --grn_csv "$GRN" --test_tfs "$TFS" --top_n "$TOP_N" \
  --out_csv "${SAMPLE}_grn_test_edges.csv"
cp "${SAMPLE}_grn_test_edges.csv" "$OUT/"
EDGES="$WORK/${SAMPLE}_grn_test_edges.csv"

# --- per group, one after another: MAKE_GRN_SEEDS ... GRN_NETWORK_ASSEMBLY ----------------------------------
for GROUP in "${GROUPS_LIST[@]}"; do
  SAFE=$(printf '%s' "$GROUP" | sed -E 's/[^A-Za-z0-9._-]+/_/g')
  echo "=== $GROUP ($SAFE)"
  mkdir -p "$WORK/$SAFE"; cd "$WORK/$SAFE"

  dk "${SAFE}_02_make_grn_seeds" make_grn_seeds.py --test_edges "$EDGES" --de_column tangram_ct --group "$GROUP" \
    --padj 0.05 --min_log2fc 0 --out_seeds seeds.csv --out_gene_map gene_map.csv
  [ -s seeds.csv ] || { echo "No seeds for $GROUP, skipped."; continue; }
  dk "${SAFE}_03_get_prior_grn" get_prior_grn.py --query_genes seeds.csv --gene_col gene --organism "$TAXID" \
    --output_path prior_grn.csv --extra_edges "$EDGES"

  if [ ! -s footprinted.rds ] && [ ! -s grn_statistics.rds ] && [ ! -s linked.rds ]; then
    dk "${SAFE}_04_peak_gene_links" peak_gene_links.R --input_rds "$MOTIF_RDS" --prior_grn prior_grn.csv \
      --gene_id_map gene_map.csv --seeds_csv seeds.csv --cluster "$GROUP" --ident "$IDENT" --peak_assay "$PEAK_ASSAY" \
      --rna_assay "$RNA_ASSAY" --fasta "$FASTA" --link_distance "$LINK_DISTANCE" --out_dir .
  fi
  if [ ! -s footprinted.rds ] && [ ! -s grn_statistics.rds ]; then
    dk "${SAFE}_05_grn_statistics" grn_statistics.R --input_rds linked.rds --seeds_csv seeds.csv \
      --fasta "$FASTA" --ident "$IDENT" --peak_assay "$PEAK_ASSAY" --rna_assay "$RNA_ASSAY" --species "$ORGANISM" \
      --workers "$STATS_WORKERS" --promoter_needed FALSE --min_cells 20 --cluster_p_cutoff 0.05 --cluster_t_min 2 \
      --cluster_fc_min 1 --delta_same_peak_bg_min 0.3 --expr_and_acc_min 0.05 --expr_given_acc_th 0 \
      --global_z_min 1.96 --global_p_cutoff 0.05 --global_fc_min 1 --out_dir .
  fi
  [ "$KEEP_RDS" = 1 ] || rm -f linked.rds
  if [ ! -s footprinted.rds ]; then
    dk "${SAFE}_06_local_footprinting" local_footprinting.R --input_rds grn_statistics.rds \
      --fasta "$FASTA" --fragments "$FRAGMENTS" --ident "$IDENT" --assay "$PEAK_ASSAY" \
      --background_size "$FOOTPRINT_BG" --max_cores "$CPUS" --output_rds footprinted.rds --footprint_edges "$EDGES"
  fi
  [ "$KEEP_RDS" = 1 ] || rm -f grn_statistics.rds
  dk "${SAFE}_07_network_assembly" network_assembly.R --input_rds footprinted.rds --prior_grn prior_grn.csv \
    --seeds_csv seeds.csv --cluster "$GROUP" --ident "$IDENT" --assay "$PEAK_ASSAY" --out_dir .

  mkdir -p "$OUT/$SAFE"
  cp seeds.csv gene_map.csv prior_grn.csv network_edges.csv motif_stats.csv peak_stats.csv "$OUT/$SAFE/"
  cp -r graphs "$OUT/$SAFE/"
  if [ -f peak_plots/links_distr.png ]; then cp peak_plots/links_distr.png "$OUT/$SAFE/"; fi
done

echo "done: $OUT"
