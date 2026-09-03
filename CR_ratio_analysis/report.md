# Connectivity-Ratio Analysis Report

## Purpose

This analysis quantifies the regional balance between long-range and short-range significant extreme-rainfall synchronization links across 100 CESM2-LENS initial-condition members and ERA5.

## Method

Node CR is `N_long / N_short`, with `N_long` defined by links longer than `10000` km and `N_short` defined by the short-link threshold. The main manuscript setting is tau_max = `10` days and short links `< 5000` km. Regional CR uses the validated `incident_unique` AR6 aggregation from the old CR notebook.

## Reliability

The reliability criterion is copied from the authoritative CR notebook: median regional `N_long >= 100` and median regional `N_short >= 100`. Low-count estimates are hatched in maps and excluded from callout-region selection.

## Main Results, tau=10, short<5000 km

Top 5 median CR regions:

region_code     region_name  median_CR   IQR_CR  ERA5_CR
        WAF  Western-Africa   3.061761 0.654206 1.745946
        WSB       W.Siberia   2.802080 0.478264 1.963684
        ENA E.North-America   2.667706 0.395597 2.534950
        EEU        E.Europe   2.651891 0.522167 2.115473
        WNA W.North-America   2.583425 0.617288 2.139276

Top 5 inter-member IQR regions:

region_code            region_name  median_CR   IQR_CR  ERA5_CR
        ARP      Arabian-Peninsula   1.125823 0.678169 0.933333
        WAF         Western-Africa   3.061761 0.654206 1.745946
        WNA        W.North-America   2.583425 0.617288 2.139276
        SAM South-American-Monsoon   1.042864 0.608529 1.148936
        WCA               W.C.Asia   2.515814 0.548107 2.811502

## Key Files

- Main figure: `figures/tau10_main/Figure_CR_tau10_short5000_MAIN.pdf`
- AR6 member statistics: `data/CR_AR6_region_member_all_tau_all_thresholds.csv`
- AR6 summary: `data/CR_AR6_region_summary_all_tau_all_thresholds.csv`
- ERA5 comparison: `tables/CR_CESM2_ERA5_AR6_comparison.csv`
- Variability ranking: `tables/CR_AR6_variability_ranking.csv`
- QC: `tables/CR_analysis_QC.csv`
