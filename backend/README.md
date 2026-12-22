# Backend

FastAPI server of the web tool.

- `main.py`: API routes and the default datasets (`DEFAULT_DATASETS`)
- `dataset_management.py`, `dataset_structure.py`: registry of the dataset folders in `data/`
- `pipeline_upload.py`: receives results of the [SWARM Nextflow pipeline](https://github.com/daisybio/SWARM-Nextflow) (`POST /api/upload_pipeline_results`)
- `group_contrast.py`, `spatial_gradient.py`, `spatial_correlation.py`, `edge_evidence.py`: interactive analyses
- `calc_multiome_scores/`: footprints computed on demand (`compute_additional_footprints.R` and the scripts it sources) and multiome analysis code
- `scripts/`: add single scores to existing dataset folders, convert older folders to the format of the pipeline
- `resources/`: lookup tables read at runtime

Datasets go to `data/`, which is not tracked. Copy `.env.example` to `.env` and set `SESSION_SECRET_KEY` before starting the server.
