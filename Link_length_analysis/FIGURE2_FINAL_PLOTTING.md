# Final Figure 2 plotting workflow

The NPJ revision is plotting-only. The original analysis remains in `/home/mircore/Desktop/era5_daily_1p5/ICV_1_Sep/Link_length_analysis` and was not modified.

## Notebook cell classification

- Cells 0–7: original setup, input discovery, helper definitions, and network inventory.
- Cell 8: **potentially heavy** cache-building branch. It remains guarded by `force_rebuild_cache=False`, but it is not required for the final figures and is not executed by the final plotting cell.
- Cells 9–13: original derived summaries and comparisons. These are already cached and were not rerun.
- Cells 14–15: legacy plotting helpers/generator retained for provenance. Automatic legacy figure generation is disabled.
- Cells 16–20: original diagnostics, documentation, and QC; not required for replotting.
- Final cells 21–23: safe NPJ plotting-only entry point. Edit `PLOT_STYLE`, then run the final function cell.

## Safe command-line entry point

```bash
/home/mircore/anaconda3/bin/python plot_figure2_final.py
```

This loads only completed CSV/Parquet products. If the local Parquet engine is unavailable, the code automatically reads the corresponding completed CSV cache. It does not open adjacency matrices.

## New lightweight summary

`data/zonal_spatial_sd_profiles_all_tau.csv` contains the requested panel-D quantity for all cached tau values. For every member and latitude, it is the standard deviation over valid longitudes of cached node mean link length. The saved CESM columns are the member mean and 5th/95th percentiles of that spatial SD; the ERA5 column is the spatial SD over valid longitudes.

The previous inter-member SD of zonal means is excluded from the final figures. Its plotting function remains available as `plot_old_icv_spread_diagnostic()`, but no legacy diagnostic figures are generated.

## Outputs

- `figures/tau10_main/`: tau 10 combined main figure and panels (a)--(f)
- `figures/tau03_supplementary/`: tau 3 combined SI figure and panels (a)--(f)
- `figures/tau05_supplementary/`: tau 5 combined SI figure and panels (a)--(f)
- `figures/tau08_supplementary/`: tau 8 combined SI figure and panels (a)--(f)
- `figures/tau15_supplementary/`: tau 15 combined SI figure and panels (a)--(f)
- `tables/Figure2_all_tau_plot_manifest.csv`
