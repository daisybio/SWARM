#!/usr/bin/env python
"""46b step 0: cell2location total cells per spot (sum of all c2l_* abundance columns of spots_at10_4a.parquet except the derived c2l_axis, c2l_axis_AC,
c2l_malignant_frac, c2l_injury_frac; the 18 columns incl. Undefined) -> results/46b_c2l_total_counts_at10_4a.csv (header: spot,c2l_total_cells), the density-prior file for Tangram variant D3.
Run: python -I 46b_make_c2l_prior.py | tee results/46b_make_c2l_prior.log"""
import pandas as pd
t = pd.read_parquet("/path/to/swarm_data/03_job_data/gbm_axis/spots_at10_4a.parquet")
cols = [c for c in t.columns if c.startswith("c2l_") and c not in ("c2l_axis", "c2l_axis_AC", "c2l_malignant_frac", "c2l_injury_frac")]
tot = t[cols].sum(1); print(len(cols), "columns:", cols); print(tot.describe().round(3).to_string(), f"\nCV {tot.std() / tot.mean():.3f}")
tot.rename("c2l_total_cells").rename_axis("spot").to_csv("results/46b_c2l_total_counts_at10_4a.csv")
