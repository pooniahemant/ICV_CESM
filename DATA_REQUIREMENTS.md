# Data requirements

Raw climate data and computationally large network intermediates are not part
of the public repository.  The copied analysis directories may contain local
derived tables for immediate figure reproduction; large tables and caches are
ignored by Git and should be distributed separately with the paper’s data
archive.

## Raw inputs

CESM2-LENS2 expects one folder per member:

```text
CESM_LENS/cesm2_lens_daily_prect_1980_2014/raw/
  member_001/*.nc
  ...
  member_100/*.nc
```

Files must expose daily `PRECT` and latitude, longitude, and time coordinates
covering 1980–2014.  The production code converts `PRECT` to mm/day.

ERA5 WeatherBench2 expects monthly files:

```text
ERA5_reanalysis_weatherbench2_JJA_1p5deg/daily_jja_global_1p5/
  era5_wb2_daily_precip_ZUV200_YYYY_MM.nc
```

Files must contain `TP_mm_day` or `TP_m`; the production ERA5 file also carries
`Z200`, `U200`, and `V200` through regridding.  Only JJA files for 1981–2014 are
selected.

## Large intermediate and final products

The historical production paths were rooted at
`/mnt/nas/home_aman/era5_daily_1p5/`.  A portable reproduction may use any
large-work directory, but the path constants in the copied scripts must be
updated consistently.  Expected products are:

```text
CESM_LENS_JJA_PRECT_3deg/
  member_XXX_PRECT_JJA_1980_2014_3deg_bilinear.nc
CESM_LENS_JJA_PRECT_3deg_event_series/
  member_XXX_p95_wetday_event_series_3deg_JJA.{nc,npz}
  member_XXX_p95_node_metadata_3deg_JJA.csv
CESM_LENS_3deg_multi_tau_corrected_ES_Cij_Qij_qij/
  member_XXX_tau03_05_08_10_15_corrected_Cij_Cji_Qij_qij_ESij.npz
CESM_ES_FINAL_NETWORKS_500SURR/
  common_nodes/
  null_models/{undirected_Q,directed_q}/tauTT/
  adjacency/{undirected,directed}/tauTT/
  manifests/
```

ERA5 preprocessing and dense validated products are written below
`ICV paper/results/ERA5_weatherbench2_global_3deg/`; final sparse networks were
archived under `ERA5_ES_FINAL_NETWORKS_500SURR/` with the same common-node,
null-model, adjacency, and manifest layout.

Final filenames and original absolute locations are listed in
`workflow/provenance/manifests/`.  These manifests are small and included; the
Qij/qij arrays, NetCDF fields, null caches, and adjacency archives are not.

## Figure-only inputs

The four analysis folders contain small summaries plus local large tables and
Parquet/NPZ caches from the completed calculations.  To reproduce figures from
a fresh Git clone, obtain the corresponding derived-data bundle and restore
each folder’s `data/` and `cache/` files at the paths recorded in that folder’s
`resolved_input_paths.csv`, metadata JSON, README, or output manifest.  The
original final-network roots can instead be mounted at the paths recorded by
the network manifests and the analysis notebooks rerun from adjacency files.

