![SWARM](all_yellow_cursive_white.svg)

# SWARM

SWARM is a web tool for exploring gene regulation in spatial transcriptomics data. It shows gene expression, transcription factor and pathway activity, regulons, ceRNA modules, ligand-receptor pairs, motif accessibility and footprints on the tissue, and tests them between groups of spots and along spatial gradients.

- Hosted instance with example datasets: <https://daisybio.ls.tum.de/swarm/>
- Pipeline that computes the results shown here: [daisybio/SWARM-Nextflow](https://github.com/daisybio/SWARM-Nextflow)
- Code to reproduce the use cases of the paper: [use_cases](use_cases/README.md)

![Overview](overview.png)

## Development

`launch.sh` starts the backend (port 3000) and the frontend (port 4200) with live reload; the conda environment it needs is described at the top of the script.

```sh
bash launch.sh
```

To start them separately:

```sh
python backend/main.py          # backend
cd frontend && npm install && npm start   # frontend
```

## Self-hosting

SWARM runs as two Docker containers (`docker-compose.yml`). `swarm-backend` is the FastAPI server. `swarm-frontend` is nginx, which serves the web app and passes API calls on to the backend. Your data never leaves your machine: you put the pipeline output into a folder, and the backend serves it from there.

**Requirements:** Docker with Compose v2 (`docker compose`, not the old `docker-compose`), and enough memory for the datasets you load. A multiome dataset takes about 1.5 GB in memory, and the default limit is 32 GB.

1. **Get the code**
   ```sh
   git clone https://github.com/daisybio/SWARM.git
   cd SWARM
   ```
2. **Set a session secret** (required: the backend will not start without it)
   ```sh
   cp backend/.env.example backend/.env
   python -c "import secrets; print(secrets.token_hex(32))"   # paste the output after SESSION_SECRET_KEY= in backend/.env
   ```
3. **Put your data in place.** Run the [SWARM Nextflow pipeline](https://github.com/daisybio/SWARM-Nextflow). It writes one folder per sample and stage to `<outdir>/swarm_outputs/<sample>_<stage>/`. Copy (or move) each folder you want to show, unchanged, into `backend/data/`:
   ```sh
   mkdir -p backend/data
   cp -r <outdir>/swarm_outputs/<sample>_<stage> backend/data/
   ```
   Keep the whole folder: the AnnData, `hexagons.geojson`, `extra/`, `multiome/` and `job_<sample>_<stage>_config.json`. The config file is what makes the folder count as a dataset. Its id becomes `builtin_<folder name>`, and the name shown in the app comes from the config. You don't need to edit any code.
4. **Start it**
   ```sh
   docker compose up -d --build
   ```
   The app is then at `http://localhost:4204`. To serve it under a domain, point your own reverse proxy (or the host's nginx) at port 4204.
5. **Load the datasets.** At the start of a session, the app asks which datasets to load (**Load datasets** in the top bar asks again). Every folder in `backend/data/` with a config is listed there. The datasets named in `DEFAULT_DATASETS` in `backend/main.py` are pre-ticked. Entries there whose folder does not exist are skipped, so you can leave the list as it is.

**Adding or removing datasets later:** change the folders in `backend/data/` and restart the backend (`docker compose restart swarm-backend`). The folder list is read once, at startup.

**Settings** (in a `.env` file next to `docker-compose.yml`). Leave `SWARM_REGISTRY` at its default (`true`): `false` is only for development (`launch.sh`).
- `SWARM_CPU_LIMIT`, `SWARM_MEM_LIMIT`: the resource limits of the backend container (defaults 8 CPUs and 32g).

`backend/data` is mounted read-only into the container, so the app never changes your files. `backend/data` is gitignored, so `git pull` doesn't touch it either. For local development without Docker, see **Development** above.

## Uploading results

SWARM shows the results of the [SWARM Nextflow pipeline](https://github.com/daisybio/SWARM-Nextflow), which does all computation. The pipeline writes one folder per sample and stage to `<outdir>/swarm_outputs/<sample>_<stage>/`. To show your own results, place such a folder in `backend/data/` as described under **Self-hosting**.

The backend can also receive result folders from the browser (`backend/pipeline_upload.py`); the **Upload results** button for it is hidden in the web app and can be enabled in `frontend/src/app/app.component.html`. An upload is a result folder, `swarm_outputs/` itself, or a `.zip` / `.tar.gz` of them, and is seen only by the browser session that sent it. Limits: 5000 MB as sent (`SWARM_MAX_UPLOAD_MB`, and `client_max_body_size` in `nginx.conf`), 20000 MB unpacked (`SWARM_MAX_UNPACKED_MB`) and 20000 files (`SWARM_MAX_UPLOAD_FILES`).

## Data format

The pipeline writes this format. The list below is for datasets prepared in another way: counts and scores are read from an AnnData file.

- **Counts**
  - Stored in `anndata.X`
- **Observations (per Spot)**
  - Stored in `anndata.obs` (all observation columns will be shown, so make sure to clean your anndata before upload). 
- **Clustering**
  - Save the Leiden clustering for Leiden-based scores in `anndata.obs["leiden"]`
- **Gene-wise scores**
  - Moran's I: stored in `anndata.uns["moranI"]` as DataFrame with columns:
    - `I`
    - `pval_norm`
    - `var_norm`
    - `pval_norm_fdr_bh`
  - Geary's C: stored in `anndata.uns["gearyC"]` as DataFrame
    - `C`
    - `pval_norm`
    - `var_norm`
    - `pval_norm_fdr_bh`
- **Leiden cluster scores**
  - Leiden centrality: stored in `anndata.uns["leiden_centrality_scores"]` as DataFrame with columns: 
    - `degree_centrality`
    - `average_clustering`
    - `closeness_centrality`
  - Leiden co-occurrence: stored in `anndata.uns["leiden_co_occurrence"]` as dictionary with entries:
    - `interval` (singular): interval boundaries, array of shape `(n_intervals - 1,)`
    - `occ`: 3D array of shape `(n_clusters, n_clusters, n_intervals)` (the number of intervals is set when the scores are computed)
  - Leiden neighborhood enrichment: stored in `anndata.uns["leiden_nhood_enrichment"]` as dictionary with entries:
    - `count` (singular): array of shape `(n_clust, n_clust)` — written by squidpy but never read by SWARM
    - `zscore`: array of shape `(n_clust, n_clust)` — the entry the Cluster Information panel plots

  Note the cluster key is effectively fixed to `leiden`: squidpy stores results computed for
  another `obs` column under `uns["<thatcolumn>_*"]`, but
  [visium_to_geojson.py](backend/visium_to_geojson.py) only ever reads the three `leiden_*` names
  above, so results computed under any other key never reach the frontend. Leiden labels must also
  cast to `int` — a non-integer label silently empties `meta.leiden_cluster_annotations`.
- **Regulon scores**
  - Gene sets: stored in `anndata.uns["genie_genesets"]` and `anndata.uns["sponge_genesets"]` as dictionaries with format:
    - `regulator`: `[gene1, gene2, ..., geneN]`
    - The two use different identifier types for the regulator keys: GENIE3 gene sets are keyed by
      gene symbol (e.g. `CEBPA`), SPONGE gene sets by Ensembl gene ID (e.g. `ENSG00000034239`).
  - AUCell: stored in `anndata.obsm["aucell_scores_{sponge|genie3}"]` as DataFrames with regulators as columns.
  - GSVA: stored in `anndata.obsm["spongeffects_GSVA_scores_{sponge|genie3}"]` as DataFrames with regulators as columns.
  - ssGSEA: stored in `anndata.obsm["spongeffects_ssGSEA_scores_{sponge|genie3}"]` as DataFrames with regulators as columns.
  - Viper: stored in `anndata.obsm["viper_scores_genie3"]` as DataFrame with regulators as columns.
- **DGEA**
  - Stored in the GeoJSON metadata under `meta["dgea"]`: for each grouping column, the levels, group sizes and, per comparison, the marker table and heatmap values. The pipeline computes it; `backend/scripts/backfill_dgea_grouping.py` adds further grouping columns.
- **Tangram**
  - Cell type compositions: stored in `anndata.obsm["tangram_ct_pred"]` as DataFrame with cell types as columns.
- **LIANA+ scores**
  - Ligand receptor relationships:
    - Cosine similarity: stored in `anndata.obsm["ligand_receptor_cosine_similarity"]` as array of shape (n_spots, n_interactions)
    - P-value: stored in `anndata.obsm["ligand_receptor_p_value"]` as array of shape (n_spots, n_interactions)
    - Category: stored in `anndata.obsm["ligand_receptor_category"]` as array of shape (n_spots, n_interactions)
    - NMF factors: stored in `anndata.obsm["ligand_receptor_NMF_factors"]` as DataFrame with factors as columns.
    - Global scores: stored in `anndata.uns["ligand_receptor_global_scores"]` as DataFrame with columns:
      - `cosine_similarity_mean`
      - `cosine_similarity_std`
      - `ligand_receptor_morans`: Moran's R score
    - Interaction names: stored in `anndata.uns["liana_columns"]["ligand_receptor"]` as array of shape (n_interactions,)
  - Cell type composition - TF activity similarity:
    - Cosine similarity: stored in `anndata.obsm["cell_comp_tf_activity_cosine_similarity"]` as array of shape (n_spots, n_interactions)
    - Category: stored in `anndata.obsm["cell_comp_tf_activity_category"]` as array of shape (n_spots, n_interactions)
    - Global scores: stored in `anndata.uns["cell_comp_tf_activity_global_scores"]` as DataFrame with columns:
      - `cosine_similarity_mean`
      - `cosine_similarity_std`
    - Interaction names: stored in `anndata.uns["liana_columns"]["cell_comp_tf_activity"]` as array of shape (n_interactions,)
  - TF activity:
    - ULM score: stored in `adata.obsm["tf_activity_score_ulm"]` as DataFrame with TFs as columns.
    - ULM p-adjusted value: stored in `adata.obsm["tf_activity_padj_ulm"]` as DataFrame with TFs as columns.
  - Pathway activity:
    - MLM score: stored in `adata.obsm["pathway_activity_score_mlm"]` as DataFrame with pathways as columns.
    - MLM p-adjusted value: stored in `adata.obsm["pathway_activity_padj_mlm"]` as DataFrame with pathways as columns.

We furthermore use GRNs computed using sponge and genie3, both CSV-formatted.

Genie:

```csv
regulatoryGene,targetGene,weight
FOXM1,KIF20A,0.06364686682258
```

Sponge:

```csv
geneA,geneB,df,cor,pcor,mscor,p.val,p.adj
ENSG00000182141,ENSG00000258630,1,0.121684631317227,0.0764637550413806,0.0452208762758468,0.029426,0.519790968019617
```

## License

[MIT](LICENSE)
