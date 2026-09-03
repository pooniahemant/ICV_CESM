# Directed Divergence Final

This folder contains the final directed network divergence products for land and ocean domain-specific directed Event Synchronization networks.

## Inputs

Final 500-surrogate significant directed adjacency products are reused from the CESM2-LENS and ERA5 final network directories on the NAS. No Event Synchronization, q/Q, null, or significance calculations are rerun.

## Main configuration

Main tau_max: 3 days. Sensitivity tau values: 3, 5, 8, 10, 15. Directed edges are restricted to d < 2500 km.

## Outputs

Main figure: `/home/mircore/Desktop/era5_daily_1p5/ICV_1_Sep/Directed_divergence_final/figures/tau03_main/Figure4_Directed_Divergence_tau03.png`.

Scientific methodology: `methodology.md`.

Scientific report: `report.md`.
