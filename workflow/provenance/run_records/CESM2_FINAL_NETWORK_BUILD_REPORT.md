# FINAL NETWORK BUILD REPORT

Generated: 2026-09-01T14:46:22

## Common nodes

COMMON_NODE_INDEX.npz: `/mnt/nas/home_aman/era5_daily_1p5/CESM_ES_FINAL_NETWORKS_500SURR/common_nodes/COMMON_NODE_INDEX.npz`
COMMON_NODE_INDEX.csv: `/mnt/nas/home_aman/era5_daily_1p5/CESM_ES_FINAL_NETWORKS_500SURR/common_nodes/COMMON_NODE_INDEX.csv`
Common node count: 6722

## Source products

Corrected Qij/qij files found: 100 / 100
Existing shared100 undirected files retained: 100 / 100
Validated old implementation: `/home/mircore/Desktop/era5_daily_1p5/clean_regridding_workflow/executed_smoke/member001_multi_tau_corrected_es_and_null_networks.ipynb`
Old 500-surrogate lookup reused: `/mnt/nas/home_aman/era5_daily_1p5/CESM_LENS_3deg_multi_tau_pairwise_null_networks/member_001_tau03_05_08_10_15_pairwise_null_lookup_500surrogates.csv`

## Null method

Surrogate event times preserve event counts `(M,N)` and are sampled uniformly without replacement over the same temporal support.
Undirected threshold: `Qij > Qij_p99p5`.
Directed threshold: `q_li > abs_qij_p99p5`, with `q_li=-q_stored`; positive q_li means source leads target.
N_SURROGATES = 500
Significance percentile = 99.5

## Undirected nulls
tau03: `/mnt/nas/home_aman/era5_daily_1p5/CESM_ES_FINAL_NETWORKS_500SURR/null_models/undirected_Q/tau03/shared_Q_null_tau03_500surrogates.npz` complete=True
tau05: `/mnt/nas/home_aman/era5_daily_1p5/CESM_ES_FINAL_NETWORKS_500SURR/null_models/undirected_Q/tau05/shared_Q_null_tau05_500surrogates.npz` complete=True
tau08: `/mnt/nas/home_aman/era5_daily_1p5/CESM_ES_FINAL_NETWORKS_500SURR/null_models/undirected_Q/tau08/shared_Q_null_tau08_500surrogates.npz` complete=True
tau10: `/mnt/nas/home_aman/era5_daily_1p5/CESM_ES_FINAL_NETWORKS_500SURR/null_models/undirected_Q/tau10/shared_Q_null_tau10_500surrogates.npz` complete=True
tau15: `/mnt/nas/home_aman/era5_daily_1p5/CESM_ES_FINAL_NETWORKS_500SURR/null_models/undirected_Q/tau15/shared_Q_null_tau15_500surrogates.npz` complete=True

## Directed nulls
tau03: `/mnt/nas/home_aman/era5_daily_1p5/CESM_ES_FINAL_NETWORKS_500SURR/null_models/directed_q/tau03/shared_q_null_tau03_500surrogates.npz` complete=True
tau05: `/mnt/nas/home_aman/era5_daily_1p5/CESM_ES_FINAL_NETWORKS_500SURR/null_models/directed_q/tau05/shared_q_null_tau05_500surrogates.npz` complete=True
tau08: `/mnt/nas/home_aman/era5_daily_1p5/CESM_ES_FINAL_NETWORKS_500SURR/null_models/directed_q/tau08/shared_q_null_tau08_500surrogates.npz` complete=True
tau10: `/mnt/nas/home_aman/era5_daily_1p5/CESM_ES_FINAL_NETWORKS_500SURR/null_models/directed_q/tau10/shared_q_null_tau10_500surrogates.npz` complete=True
tau15: `/mnt/nas/home_aman/era5_daily_1p5/CESM_ES_FINAL_NETWORKS_500SURR/null_models/directed_q/tau15/shared_q_null_tau15_500surrogates.npz` complete=True

## Undirected adjacency matrices
tau03: 100 / 100 at `/mnt/nas/home_aman/era5_daily_1p5/CESM_ES_FINAL_NETWORKS_500SURR/adjacency/undirected/tau03`
tau05: 100 / 100 at `/mnt/nas/home_aman/era5_daily_1p5/CESM_ES_FINAL_NETWORKS_500SURR/adjacency/undirected/tau05`
tau08: 100 / 100 at `/mnt/nas/home_aman/era5_daily_1p5/CESM_ES_FINAL_NETWORKS_500SURR/adjacency/undirected/tau08`
tau10: 100 / 100 at `/mnt/nas/home_aman/era5_daily_1p5/CESM_ES_FINAL_NETWORKS_500SURR/adjacency/undirected/tau10`
tau15: 100 / 100 at `/mnt/nas/home_aman/era5_daily_1p5/CESM_ES_FINAL_NETWORKS_500SURR/adjacency/undirected/tau15`
TOTAL = 500 / 500

## Directed adjacency matrices
tau03: 100 / 100 at `/mnt/nas/home_aman/era5_daily_1p5/CESM_ES_FINAL_NETWORKS_500SURR/adjacency/directed/tau03`
tau05: 100 / 100 at `/mnt/nas/home_aman/era5_daily_1p5/CESM_ES_FINAL_NETWORKS_500SURR/adjacency/directed/tau05`
tau08: 100 / 100 at `/mnt/nas/home_aman/era5_daily_1p5/CESM_ES_FINAL_NETWORKS_500SURR/adjacency/directed/tau08`
tau10: 100 / 100 at `/mnt/nas/home_aman/era5_daily_1p5/CESM_ES_FINAL_NETWORKS_500SURR/adjacency/directed/tau10`
tau15: 100 / 100 at `/mnt/nas/home_aman/era5_daily_1p5/CESM_ES_FINAL_NETWORKS_500SURR/adjacency/directed/tau15`
TOTAL = 500 / 500

TOTAL FINAL ADJACENCY MATRICES = 1000 / 1000

BUILD_COMPLETE = TRUE