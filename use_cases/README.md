# Use cases of the SWARM paper

Scripts behind the breast cancer and glioblastoma use cases: the offline controls, the numbers and the figures. They start from the result folders of the [SWARM Nextflow pipeline](https://github.com/daisybio/SWARM-Nextflow), which holds the samplesheets, parameters and preprocessing of the use cases (`pipeline_usecase_preprocessing/`). The interactive results of the paper can be opened in the [hosted web tool](https://daisybio.ls.tum.de/swarm/).

## Before you run them

- **Paths.** Inputs are given as placeholders at the top of each script. Replace them once, for example:
  ```sh
  grep -rl '/path/to/' use_cases | xargs sed -i 's#/path/to/swarm_data#/data/swarm#g; s#/path/to/SWARM-Nextflow#/code/SWARM-Nextflow#g; s#/path/to/SWARM\b#/code/SWARM#g'
  ```
  `/path/to/swarm_data` holds `01_raw_data/` (downloads), `03_job_data/` (pipeline runs and intermediate files) and `04_live/data/` (the folders served by the web tool). `/path/to/nextflow_work` is the Nextflow work directory. The hashes in those paths belong to our run, so take the matching files of your own run.
- **Environment.** Python 3.12 with numpy, pandas, scipy, scikit-learn, statsmodels, anndata, h5py, pyarrow, matplotlib and decoupler 2. Scripts that call pipeline code or Tangram run in the pipeline containers, as noted in their headers.
- **Working directory.** Run each script from its own folder (`use_cases/<case>/analysis`). Tables go to `results/`, plots to `figures/`. Neither is part of this repository.
- **Numbering.** Script numbers are identifiers, not a strict order; the order is given below. Headers may mention numbers of exploratory scripts that are not needed for the paper and not included.
- **Reproducibility.** The glioblastoma mapping used Tangram with its defaults, which sets no random seed. A new pipeline run therefore gives slightly different mapped scores. Table S2 (scripts 25 and 26) quantifies how much the main result depends on the mapping. The statistical tests use fixed seeds.

## Data

| Use case | Data | Source |
|---|---|---|
| Breast cancer | Visium sections M2, M5, M8, M11 (GSM6592049, GSM6592052, GSM6592055, GSM6592058) with pathologist annotation | GEO GSE213688 |
| Breast cancer | single-cell reference | GEO GSE176078 |
| Glioblastoma | Visium, multiome and Xenium of tumours AT3, AT10 and AT11 | ArrayExpress E-MTAB-17183, BioImage Archive S-BIAD2898 |
| Glioblastoma | TCGA-GBM mRNA, miRNA and clinical data | cBioPortal study `gbm_tcga_pub`, UCSC Xena |

For the breast cancer scripts, put `filtered_feature_bc_matrix.h5`, `tissue_positions_list.csv.gz` and `pathologist_annotations.csv.gz` of M2 into `brca/analysis/results/140_geo_m2/`, and those of M5, M8 and M11 into `brca/analysis/results/143_geo_sections/`, with their GEO file names. `backend/scripts/build_geo_visium_section.py` turns a section into a dataset of the web tool.

## Breast cancer (`brca/analysis`)

| Script | Purpose |
|---|---|
| `143_stroma_pathway_replication.py` | fibrous vs lymphocyte-rich stroma, PROGENy pathways in all four sections |
| `145_stroma_controls.py` | control for measured lymphocyte markers, competitive gene-set test |
| `146_lymphocyte_measurement_error.py` | bounds for measurement error of the lymphocyte module |
| `149_stroma_box_residuals.py --m2-all` | per-spot values of the box plots |
| `157_figure_stroma_usecase_v9.py` | **main breast cancer figure** (needs 145, 146 and 149) |
| `158_m2_gene_layer_allspots.py`, `159_m2_live_numbers_allspots.py` | gene-level result and the numbers shown by the web tool |
| `132_reconcile_layer_numbers.py` | agreement of the deconvolution scores with marker genes |
| `133_gene_replication_spatial_null.py`, `139_replication_m8_m11.py` | gene-level replication across sections with spatial nulls |
| `155_gradient_region_null_calibration.py` | calibration of the Spatial Gradient null |

## Glioblastoma (`gbm/analysis`)

Run the steps in this order.

| Step | Scripts | Purpose |
|---|---|---|
| 1 | `15`, `18`, `93` | scores on the measured counts, histopathology columns |
| 2 | `32_axis_prep`, `33_build_axis_notebook`, `30` | cached nucleus and spot tables, injury axis, unannotated hotspot |
| 3 | `22`, `22b`, `33e`, `33i`, `33j`, `43`, `44`, `50b`, `102` | AP-1 accessibility: distance to the hypoxia hotspot, cell types, motif families, gradients |
| 4 | `25`, `26`, `29`, `35`, `46b` | robustness to the Tangram settings |
| 5 | `32_mapping_mass_check`, `33_chromvar_projection_check`, `34_*` | checks of the projection and its mass normalisation |
| 6 | `104`, `106`, `107`, `110`, `113`, `146`, `59` | SPONGE network on TCGA-GBM, module scores in space and in bulk |
| 7 | `158`, `160` | projected AP-1 footprints |
| 8 | `161`, `162`, `162b` | ATAC support of regulon edges |

`30` reads tables of `25`, and `32_axis_prep` reads the hotspot mask written by `30`, so run `25` before step 2.

| Output | Script |
|---|---|
| **Main glioblastoma figure** | `166_figure_gbm_usecase_v8.py` |
| Fig. S1 | `133_figure_gbm_supplement.py` |
| Fig. S2 | `151_figure_sponge_options.py` (option A) |
| Fig. S3, S4 | `155_figure_gbm_supplement.py` |
| Fig. S5 | `160_spot_footprint_hotspot_c2l.py` |
| Fig. S7 | `165_figure_gbm_supp_offline_s7.py` |
| Table S1 | `101_supplement_ap1_motifs.py` |
| Table S2 | `154_supplement_table_s2.py` (rows from `26`) |

## Shared code

`general/map_style.py` and `general/paper_palette.py` hold the plot style, `heart_avn/analysis/spatial_contrast.py` the group contrast with Moran spectral surrogates, and `mtg/analysis/common.py` the h5ad readers.
