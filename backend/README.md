- networks/     contains one GENIE3 network and one SPONGE network 
- datasets/     contains the xenium dataset as zarr file and a visium dataset

(networks/ and datasets/ might be too large)

- gene_set_ES/  contains a R project with two main files
                - genie_regulonES.Rmd --> calculates the VIPER score (and trying other scores)
                - spongEffects.Rmd --> experimenting with spongEffects
- pipeline_upload.py  receives uploads of swarm_nextflow results (POST /api/upload_pipeline_results)
- calc_multiome_scores/  compute_additional_footprints.R for on-demand footprinting (with the two R
                scripts it sources) and multiome analysis notebooks.
- calc_R_scores/calc_scores.R, calc_python_scores/add_to_adata.py and calc_liana.py
                are run by the backfill scripts in scripts/. The rest of the former server-side
                upload pipeline (app.py, calc_python_scores/calc_scores.py, ...) is at the git
                tag legacy-upload.
