# Connectivity-Ratio Analysis

This folder contains a standalone CR analysis for CESM2-LENS and ERA5 using final statistically significant undirected Event Synchronization adjacency networks.

## Inputs

- Authoritative CR notebook: `/home/mircore/Desktop/era5_daily_1p5/ICV_NETWORK_FINAL/06_source_links/MAIN/tau_threshold_workflow/10_final_CR_median_map_histogram_callouts.ipynb`
- Link-length notebook/grid: `/home/mircore/Desktop/era5_daily_1p5/ICV_1_Sep/Link_length_analysis/01_link_length_analysis.ipynb`
- CESM adjacency manifest: `/mnt/nas/home_aman/era5_daily_1p5/CESM_ES_FINAL_NETWORKS_500SURR/manifests/UNDIRECTED_ADJACENCY_MANIFEST.csv`
- ERA5 adjacency manifest: `/mnt/nas/home_aman/era5_daily_1p5/ERA5_ES_FINAL_NETWORKS_500SURR/manifests/UNDIRECTED_ADJACENCY_MANIFEST.csv`
- AR6 node assignment: `/home/mircore/Desktop/era5_daily_1p5/MAIN/tau_threshold_workflow/outputs/CR_analysis/metrics/node_to_ar6_region.csv`

## CR Equation

`CR = N_long / N_short`, where `N_long` counts significant links with distance greater than `10000` km and `N_short` counts significant links shorter than the configured short threshold.

Short thresholds: `[2500.0, 5000.0, 6000.0, 7500.0]` km.

Main manuscript threshold: `short < 5000` km, `long > 10000` km.

## Regional Aggregation

The AR6 regional statistic preserves the old workflow's `incident_unique` convention. An undirected edge contributes once to a region if either endpoint lies in that AR6 region. Regional CR is `N_long_region / N_short_region`.

## Reliability

Low-count CR estimates are flagged when median regional `N_short < 100` or median regional `N_long < 100`. Node-level reliability uses the same count thresholds.

## Outputs

- Node member CR: `data/CR_node_member_all_tau_all_thresholds.csv`
- ERA5 node CR: `data/CR_ERA5_all_tau_all_thresholds.csv`
- AR6 member statistics: `data/CR_AR6_region_member_all_tau_all_thresholds.csv`
- AR6 summary: `data/CR_AR6_region_summary_all_tau_all_thresholds.csv`
- Global CR: `data/CR_global_member_all_tau_all_thresholds.csv`
- Variability ranking: `tables/CR_AR6_variability_ranking.csv`
- CESM-ERA5 comparison: `tables/CR_CESM2_ERA5_AR6_comparison.csv`
- Main figure: `figures/tau10_main/Figure_CR_tau10_short5000_MAIN.pdf`

## Scientific Caution

High CR means a higher ratio of long-distance to short-distance significant synchronization links. It should not be called a teleconnection strength or causal pathway without additional evidence.
