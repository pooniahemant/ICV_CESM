# FINAL ERA5 NETWORK BUILD REPORT
## Source products
Corrected ERA5 Qij/qij file: `/home/mircore/Desktop/era5_daily_1p5/ICV paper/results/ERA5_weatherbench2_global_3deg/corrected_ES/ERA5_WB2_tau03_05_08_10_15_corrected_Cij_Cji_Qij_qij_ESij.npz`
Validated ERA5 500-surrogate null/network file: `/home/mircore/Desktop/era5_daily_1p5/ICV paper/results/ERA5_weatherbench2_global_3deg/pairwise_null_networks_era5/ERA5_WB2_tau03_05_08_10_15_pairwise_null_networks_ERA5_WB2_era5_null.npz`
Validated ERA5 500-surrogate lookup CSV: `/home/mircore/Desktop/era5_daily_1p5/ICV paper/results/ERA5_weatherbench2_global_3deg/pairwise_null_networks_era5/ERA5_WB2_tau03_05_08_10_15_pairwise_null_lookup_500surrogates.csv`
Formula Qij: `(Cij + Cji) / sqrt(Si * Sj)`
Formula qij: `(Cij - Cji) / sqrt(Si * Sj)`

## Common nodes
COMMON_NODE_INDEX.npz: `/mnt/nas/home_aman/era5_daily_1p5/ERA5_ES_FINAL_NETWORKS_500SURR/common_nodes/COMMON_NODE_INDEX.npz`
COMMON_NODE_INDEX.csv: `/mnt/nas/home_aman/era5_daily_1p5/ERA5_ES_FINAL_NETWORKS_500SURR/common_nodes/COMMON_NODE_INDEX.csv`
ERA5 node count: 6836
ERA5 time steps: 3128

## Null method
Surrogates preserve event counts `(M,N)` and sample event times uniformly without replacement over the ERA5 temporal support.
N_SURROGATES = 500. Significance percentile = 99.5.
Undirected threshold: `Qij > Qij_p99p5`.
Directed threshold: `q_li > abs_qij_p99p5`, with `q_li=-q_stored`; positive q_li means source leads target.

## Undirected adjacency matrices
tau03: 1 / 1 at `/mnt/nas/home_aman/era5_daily_1p5/ERA5_ES_FINAL_NETWORKS_500SURR/adjacency/undirected/tau03`; edges=374783
tau05: 1 / 1 at `/mnt/nas/home_aman/era5_daily_1p5/ERA5_ES_FINAL_NETWORKS_500SURR/adjacency/undirected/tau05`; edges=338338
tau08: 1 / 1 at `/mnt/nas/home_aman/era5_daily_1p5/ERA5_ES_FINAL_NETWORKS_500SURR/adjacency/undirected/tau08`; edges=293583
tau10: 1 / 1 at `/mnt/nas/home_aman/era5_daily_1p5/ERA5_ES_FINAL_NETWORKS_500SURR/adjacency/undirected/tau10`; edges=276451
tau15: 1 / 1 at `/mnt/nas/home_aman/era5_daily_1p5/ERA5_ES_FINAL_NETWORKS_500SURR/adjacency/undirected/tau15`; edges=251713

## Directed adjacency matrices
tau03: 1 / 1 at `/mnt/nas/home_aman/era5_daily_1p5/ERA5_ES_FINAL_NETWORKS_500SURR/adjacency/directed/tau03`; directed_edges=196562
tau05: 1 / 1 at `/mnt/nas/home_aman/era5_daily_1p5/ERA5_ES_FINAL_NETWORKS_500SURR/adjacency/directed/tau05`; directed_edges=175829
tau08: 1 / 1 at `/mnt/nas/home_aman/era5_daily_1p5/ERA5_ES_FINAL_NETWORKS_500SURR/adjacency/directed/tau08`; directed_edges=158940
tau10: 1 / 1 at `/mnt/nas/home_aman/era5_daily_1p5/ERA5_ES_FINAL_NETWORKS_500SURR/adjacency/directed/tau10`; directed_edges=152261
tau15: 1 / 1 at `/mnt/nas/home_aman/era5_daily_1p5/ERA5_ES_FINAL_NETWORKS_500SURR/adjacency/directed/tau15`; directed_edges=145978

TOTAL FINAL ERA5 ADJACENCY MATRICES = 10 / 10

BUILD_COMPLETE = TRUE
