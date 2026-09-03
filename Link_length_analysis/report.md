# Link-Length Analysis Report

## Purpose

This notebook quantifies whether the geographical scale of synchronized extreme-rainfall connectivity is reproducible across the 100 CESM2-LENS initial-condition members and how the ensemble compares with ERA5.

## Inputs and Reused Methodology

The analysis reuses the validated link-distance and node mean-link-length methods from the three executed notebooks listed in `README.md`. It uses final statistically significant undirected Qij adjacency products from the 500-surrogate workflow. No precipitation extremes, Event Synchronization, Qij/qij, null models, significance thresholds, or adjacency matrices were regenerated.

## Mathematical Definitions

Node-wise mean link length:

`L_i = sum_j A_ij d_ij / sum_j A_ij`

where `A_ij` is the binary statistically significant undirected adjacency and `d_ij` is great-circle distance in km. If `sum_j A_ij = 0`, `L_i = NaN`.

Link-distance probability density:

`p(d_b) = count(edges in bin b) / (total_edges * bin_width_b)`

using common logarithmic bins from `10` to `20050` km with `34` bins.

Power-law exponent:

`p(d) proportional to d^(-alpha)` fitted in log-log space over `300-2500` km.

## Important Area-Weighting Distinction

Degree requires latitude/area correction because a regular latitude-longitude grid oversamples high latitudes. Mean link length is already a physical distance in km, so no `cos(latitude)` correction is applied to `L_i`.

## Main Tau = 10 Key Results

- CESM2-LENS global mean node link length: `5431.9` km.
- CESM2-LENS 5th-95th percentile range of global mean node link length: `5285.3-5553.6` km.
- ERA5 global mean node link length: `5776.8` km.
- CESM mean short-link fraction, `d < 2500 km`: `0.471`.
- ERA5 short-link fraction: `0.423`.
- CESM mean long-link fraction, `d > 10000 km`: `0.230`.
- ERA5 long-link fraction: `0.269`.
- CESM-ERA5 node-wise spatial Pearson correlation: `0.722`.
- CESM-ERA5 node-wise spatial Spearman correlation: `0.685`.
- CESM-ERA5 RMSE: `1800.6` km.
- CESM-ERA5 MAE: `1409.7` km.

## Files for Methods and Findings

- Main figure: `figures/tau10_main/Figure_link_length_tau10_MAIN.pdf`
- Supplementary tau figures: `figures/tau03_supplementary/`, `figures/tau05_supplementary/`, `figures/tau08_supplementary/`, `figures/tau15_supplementary/`
- Summary table: `tables/link_length_statistics_by_tau.csv`
- CESM-ERA5 comparison: `tables/CESM2_ERA5_link_length_comparison.csv`
- Power-law fits: `tables/link_distance_powerlaw_fits.csv`
- QC table: `tables/link_length_analysis_QC.csv`

## Interpretation Guardrails

Use phrases such as "reproducibility of the geographical scale of synchronization", "ensemble spread in link length", and "spatial correspondence with ERA5". Do not infer causal propagation mechanisms from this link-length analysis alone.
