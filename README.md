<h1><img src="swarm_logo.png" alt="" height="48" align="absmiddle"> SWARM</h1>

SWARM (Spatial Transcriptomics Webtool for Analysis of Regulation on a Map) is a code-free web tool for studying gene regulation in spatial transcriptomics data. It shows regulatory scores computed on the measured data and on mapped single-cell or multiome data as layers of one tissue map, and compares RNA-based regulatory activity with chromatin accessibility.

![SWARM feature overview](swarm_overview.png)

*Top: score layers per spot, with the data they come from. Bottom: analyses that work on every layer. M is the Tangram mapping of cells or nuclei to spots.*

- **Use it online:** <https://daisybio.ls.tum.de/swarm/>
- **Analyse your own data:** run [SWARM-Nextflow](https://github.com/daisybio/SWARM-Nextflow), then open the result folder in SWARM (see [Self-hosting](#self-hosting))
- **Reproduce the paper:** see [use_cases](use_cases/README.md)

## What it shows

| Tab | Content |
|---|---|
| Cell & Cluster | annotations and cell type composition, clusters, neighbourhood enrichment, co-occurrence, further attributes |
| Gene & Pathway Activity | gene expression, PROGENy pathway activity, differential expression, **Group Contrast**, **Spatial Gradient** |
| Regulatory Activity (RNA) | transcription factor activity and regulon scores, edge evidence, ceRNA module activity (SPONGE) |
| ATAC / Multiome | motif activity (chromVAR), Tn5 footprints, evaluation of TF-target edges against chromatin data |
| Cell–Cell Communication | ligand-receptor pairs and programs (LIANA+) |
| Spatial Correlation | spatial correlation between two features |

**Group Contrast** compares two groups of spots within a section or across sections, and **Spatial Gradient** follows features with the distance to a region. Both test against spatial null models and can adjust for sequencing depth and cell type composition. Two maps can be compared side by side. Tabs without data in a dataset are disabled.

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

`backend/data` is mounted read-only into the container, so the app never changes your files. `backend/data` is gitignored, so `git pull` doesn't touch it either. For local development without Docker, see [Development](#development).

### Browser upload

The backend can also receive result folders from the browser (`backend/pipeline_upload.py`); the **Upload results** button for it is hidden in the web app and can be enabled in `frontend/src/app/app.component.html`. An upload is a result folder, `swarm_outputs/` itself, or a `.zip` / `.tar.gz` of them, and is seen only by the browser session that sent it. Limits: 5000 MB as sent (`SWARM_MAX_UPLOAD_MB`, and `client_max_body_size` in `nginx.conf`), 20000 MB unpacked (`SWARM_MAX_UNPACKED_MB`) and 20000 files (`SWARM_MAX_UPLOAD_FILES`).

## Data format

SWARM-Nextflow writes this format, so you only need it for datasets prepared in another way. Counts and scores are read from an AnnData file.

<details>
<summary>Where each result is stored</summary>

- **Counts**
  - Stored in `anndata.X`
- **Observations (per Spot)**
  - Stored in `anndata.obs` (all columns are shown in the app, so remove those you do not need).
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
- **Motif activity** (chromVAR)
  - Spot scores: `anndata.obsm["chromvar_spot_scores"]`, spots x motifs, with the motif IDs in `anndata.uns["chromvar_motifs"]` and the motif-to-TF names in `anndata.uns["chromvar_motif_tf"]`.
  - Differential motif activity: `anndata.uns["diff_motif_activity_top_motifs"]`, one table per comparison.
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

Networks are CSV files. GENIE3 / GRNBoost2:

```csv
regulatoryGene,targetGene,weight
FOXM1,KIF20A,0.06364686682258
```

SPONGE:

```csv
geneA,geneB,df,cor,pcor,mscor,p.val,p.adj
ENSG00000182141,ENSG00000258630,1,0.121684631317227,0.0764637550413806,0.0452208762758468,0.029426,0.519790968019617
```

</details>

## Development

`launch.sh` starts the backend (port 3000) and the frontend (<http://localhost:4201>) with live rebuild. It needs `backend/.env` (step 2 of [Self-hosting](#self-hosting)), Node.js and the conda environment described at the top of the script.

```sh
cd frontend && npm install && cd ..
bash launch.sh
```

To start them separately, run `python main.py` in `backend/` and `npm start` in `frontend/` (<http://localhost:4200>).

| Folder | Content |
|---|---|
| `backend/` | FastAPI server, see [backend/README.md](backend/README.md) |
| `frontend/` | Angular app |
| `use_cases/` | scripts of the paper use cases |

## License

[MIT](LICENSE)
