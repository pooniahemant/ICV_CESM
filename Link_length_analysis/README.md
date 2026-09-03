# Link Length Analysis

This folder contains a standalone, publication-oriented analysis of the geographical scale of statistically significant undirected extreme-rainfall Event Synchronization links in CESM2-LENS and ERA5.

## Authoritative Inputs Reused

- `/home/mircore/Desktop/era5_daily_1p5/ICV paper/notebooks/01_CESM_LENS_3deg_Qij_link_distance_pdf_all100_executed.ipynb`
- `/home/mircore/Desktop/era5_daily_1p5/ICV paper/notebooks/02_CESM_LENS_3deg_Qij_node_mean_link_distance_all100_executed.ipynb`
- `/home/mircore/Desktop/era5_daily_1p5/ICV paper/notebooks/03_CESM_LENS_3deg_Qij_node_mean_and_std_link_distance_all100_executed.ipynb`

## Network Product

The workflow starts from the final 500-surrogate statistically significant undirected Qij adjacency products:

- CESM2-LENS manifest: `/mnt/nas/home_aman/era5_daily_1p5/CESM_ES_FINAL_NETWORKS_500SURR/manifests/UNDIRECTED_ADJACENCY_MANIFEST.csv`
- ERA5 manifest: `/mnt/nas/home_aman/era5_daily_1p5/ERA5_ES_FINAL_NETWORKS_500SURR/manifests/UNDIRECTED_ADJACENCY_MANIFEST.csv`

No precipitation preprocessing, Event Synchronization, Qij/qij calculation, surrogate null generation, thresholding, or adjacency construction is performed here.

## Common Node System

CESM has `6722` final nodes and ERA5 has `6836` final nodes. The direct comparison uses the strict shared `6638`-node `node_id` intersection, preserving CESM node order and validating identical latitude/longitude coordinates.

## Mean Link Length

For node `i`,

`L_i = sum_j A_ij d_ij / sum_j A_ij`

where `d_ij` is haversine great-circle distance in km. Nodes with no significant links are assigned `NaN`, not zero.

## Link-Distance PDF

The PDF follows the validated old notebook convention: logarithmic bins from `10.0` to `20050.0` km with `34` bins, normalized as `counts / (total_edges * bin_width)`.

## Profiles

Latitude and longitude profiles are first calculated independently for each CESM member. The 5th-95th percentile bands therefore represent member-to-member initial-condition spread, not spatial spread among grid cells.

## Power-Law Fit

Power-law fits use the existing short-range interval `300-2500` km and fit `p(d) proportional to d^(-alpha)` in log-log space.

## Outputs

- CESM node cache: `data/node_mean_link_length_CESM2_all_tau.csv`
- ERA5 node cache: `data/node_mean_link_length_ERA5_all_tau.csv`
- Node summary: `data/node_link_length_summary_CESM2_all_tau.csv`
- CESM link-distance PDF: `data/link_distance_pdf_CESM2_all_tau.csv`
- ERA5 link-distance PDF: `data/link_distance_pdf_ERA5_all_tau.csv`
- PDF summary: `data/link_distance_pdf_summary_CESM2_all_tau.csv`
- Profiles: `data/latitude_profiles_all_tau.csv`, `data/longitude_profiles_all_tau.csv`
- Power-law fits: `tables/link_distance_powerlaw_fits.csv`
- CESM-ERA5 comparison: `tables/CESM2_ERA5_link_length_comparison.csv`
- Summary statistics: `tables/link_length_statistics_by_tau.csv`
- Main figure: `figures/tau10_main/Figure_link_length_tau10_MAIN.pdf`

## Scientific Caution

Similarity in mean-link-length fields indicates spatial correspondence in the geographical scale of synchronization. It is not, by itself, evidence of a causal dynamical mechanism.
