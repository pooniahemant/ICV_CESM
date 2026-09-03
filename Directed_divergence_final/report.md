# Directed Network Divergence Scientific Report

## 1. Objective

Build the final land+ocean directed-divergence figure for CESM2-LENS and supplementary ERA5/tau sensitivity products using the validated domain-filtered directed-network methodology.

## 2. Products processed

CESM2-LENS members processed: 100 / 100. Tau values processed: 3, 5, 8, 10, 15. ERA5 directed networks processed for all five tau values.

## 3. Network definition

Directed link distance threshold: d < 2500 km. Direction convention: q_li = -q_stored; positive q_li means source leads target. Final mapped metric: normalized directed divergence.

## 4. Tau3 land mean divergence

Mean LAND->LAND short-distance edge count per member at tau3: 5136.4. The mapped field is the 100-member ensemble mean of `D_norm`. Across land nodes, the tau3 ensemble-mean field has range [-1.000, 0.972], spatial mean 0.004, and spatial SD 0.329. The strongest positive and negative node locations are saved in `tau03_directed_divergence_extrema_nodes.csv`.

## 5. Tau3 land source/sink agreement

Fraction of land nodes with majority source/sink agreement A >= 0.80: 0.173. Signed agreement is retained as a continuous field `P_plus - P_minus`.

## 6. Tau3 ocean mean divergence

Mean OCEAN->OCEAN short-distance edge count per member at tau3: 68643.2. The ocean panel uses the same divergence metric and color scale as land. Across ocean nodes, the tau3 ensemble-mean field has range [-0.971, 0.978], spatial mean -0.009, and spatial SD 0.301.

## 7. Tau3 ocean source/sink agreement

Fraction of ocean nodes with majority source/sink agreement A >= 0.80: 0.298.

## 8. Whole-pattern reproducibility

LAND median leave-one-out r = 0.511 with 5-95% range [0.478, 0.541]. LAND median alpha = 0.973.

OCEAN median leave-one-out r = 0.633 with 5-95% range [0.570, 0.661]. OCEAN median alpha = 0.988.

## 9. Local versus whole-pattern stability

Moderate whole-pattern reproducibility can coexist with limited A >= 0.80 local sign agreement. This is interpreted as ensemble-scale directional organization with realization-sensitive local node roles.

## 10. ERA5 comparison

Tau3 CESM-vs-ERA5 LAND Pearson r = 0.263; sign agreement = 0.554; high-agreement-node sign agreement = 0.706.

Tau3 CESM-vs-ERA5 OCEAN Pearson r = 0.550; sign agreement = 0.663; high-agreement-node sign agreement = 0.835.

## 11. Tau sensitivity

Tau sensitivity statistics are saved in `directed_tau_summary.csv`. Figures for tau = 5, 8, 10, and 15 repeat the same four-panel structure as the tau3 main figure.

## 12. Scientific interpretation

The figure distinguishes the ensemble-mean directional source/sink imbalance from node-wise source/sink sign recurrence. The result should not be framed as every node being stable.

## 13. What is NOT supported

The analysis does not establish causal propagation, atmospheric mass divergence, or invariance of all local source/sink roles.

## 14. Figure 4 interpretation

Panels a and c show ensemble-mean directed divergence for land and ocean domain-specific networks. Panels b and d show signed source/sink agreement with black dots at high-agreement nodes.

## 15. Paper readiness

PASS WITH CAUTION. The products are complete; interpretation should emphasize coexistence of broad pattern reproducibility and local role sensitivity.
