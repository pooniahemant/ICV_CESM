# Degree Analysis

This folder contains the area-corrected degree-centrality analysis for the 100-member CESM2-LENS extreme-precipitation synchronization networks with ERA5 comparison.

## Inputs

- CESM2-LENS undirected adjacency manifest: `/mnt/nas/home_aman/era5_daily_1p5/CESM_ES_FINAL_NETWORKS_500SURR/manifests/UNDIRECTED_ADJACENCY_MANIFEST.csv`
- CESM2-LENS common nodes: `/mnt/nas/home_aman/era5_daily_1p5/CESM_ES_FINAL_NETWORKS_500SURR/common_nodes/COMMON_NODE_INDEX.csv`
- ERA5 undirected adjacency manifest: `/mnt/nas/home_aman/era5_daily_1p5/ERA5_ES_FINAL_NETWORKS_500SURR/manifests/UNDIRECTED_ADJACENCY_MANIFEST.csv`
- ERA5 nodes: `/mnt/nas/home_aman/era5_daily_1p5/ERA5_ES_FINAL_NETWORKS_500SURR/common_nodes/COMMON_NODE_INDEX.csv`

## Network Product

The notebook uses the final statistically significant undirected Qij adjacency products from the 500-surrogate p99.5 workflow. It does not recompute extremes, Event Synchronization, Qij/qij, null models, thresholds, or adjacency matrices.

## Degree Metric

The unnormalized area-corrected degree is preserved as:

`degree_corrected = sum_j A_ij cos(latitude_j)`

The publication metric is:

`degree_centrality_area = sum_j A_ij cos(latitude_j) / sum_(j != i) cos(latitude_j)`

This is the fraction of possible destination-area-weighted connectivity at node i. Raw degree and unnormalized area-corrected degree are retained in tables for QC/backward compatibility.

## Event Mask

`valid_event` uses the project-standard `minimum_events_per_node` stored in the source corrected ES files where available; otherwise it falls back to `event_count > 0`.

## Tau Values

Main manuscript tau: `10` days.

Supplementary tau values: `[3, 5, 8, 10, 15]` days.

## Important ERA5 Handling

CESM has `6722` final common nodes and ERA5 has `6836` full nodes. For direct comparison, both are subsetted and reordered to their strict common `6638`-node intersection by `node_id` before degree calculation. CESM-only nodes excluded: `84`. ERA5-only nodes excluded: `198`.

## Outputs

- Master CESM degree CSV: `data/degree_values_CESM2_all_tau.csv`
- Master ERA5 degree CSV: `data/degree_values_ERA5_all_tau.csv`
- Node summary: `data/degree_summary_by_node_all_tau.csv`
- Member summary: `data/degree_summary_by_member_all_tau.csv`
- Pairwise correlations: `data/pairwise_spatial_correlations_all_tau.csv`
- Pairwise correlation summary: `tables/pairwise_pattern_correlation_summary.csv`
- CESM-ERA5 spatial comparison: `tables/CESM2_ERA5_degree_centrality_comparison.csv`
- CESM PDFs: `data/degree_pdf_CESM2_all_tau.csv`
- ERA5 PDFs: `data/degree_pdf_ERA5_all_tau.csv`
- Statistical table: `tables/degree_statistics_by_tau.csv`
- Captions: `tables/figure_captions.txt`

## Execution

Run `01_degree_analysis.ipynb` from top to bottom. By default it reloads cached degree tables and derives `degree_centrality_area` without reopening adjacency matrices. Set `CONFIG["FORCE_REBUILD_DEGREE_CACHE"] = True` only if the one-time adjacency extraction pass must be repeated.

## Assumptions

No additional cosine weighting is applied to pairwise spatial correlations because the degree-centrality field itself already uses destination-area weighting.
