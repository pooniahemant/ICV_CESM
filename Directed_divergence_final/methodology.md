# Directed Network Divergence Methodology

## Scientific objective

This analysis tests ensemble-scale directional organization in significant directed Event Synchronization networks and separates it from node-wise recurrence of source-like and sink-like roles.

## Methodological template

The workflow follows the read-only reference notebook `03_landmasked_directed_network_divergence_pathways_executed.ipynb`. The reference filters significant directed edges by domain before recomputing out-degree, in-degree, and divergence.

## Why tau=3 is the main directed case

The main directed case uses tau_max = 3 days because short-lag directed ES is intended to resolve temporal event precedence. Tau = 5, 8, 10, and 15 days are retained as sensitivity tests.

## Directed edge definition

The final adjacency products use the validated convention `q_li = -q_stored`; positive accepted directed edges are source-to-target. A retained edge `i -> j` increments `k_out(i)` and `k_in(j)`.

## Short-distance restriction

All directed analyses retain only edges with great-circle distance `d_ij < 2500 km`, matching the reference directed pathway workflow.

## Domain-specific network construction

For the land network, an edge is retained only when both source and target nodes are retained land nodes. Antarctica is excluded from land using latitude <= -60.0 degrees. For the ocean network, an edge is retained only when both source and target nodes are ocean nodes. Degrees are recomputed after domain filtering.

## Out-degree and in-degree

`k_out,i = sum_j A_i->j` and `k_in,i = sum_j A_j->i` within the selected domain-specific edge set.

## Raw divergence

`D_raw,i = k_out,i - k_in,i`.

## Normalized divergence

`D_norm,i = (k_out,i - k_in,i)/(k_out,i + k_in,i)`, defined only where `k_out + k_in >= 1`. Zero-degree nodes are set to NaN, not zero.

## Source/sink sign agreement

For each node, `P_plus`, `P_minus`, and `P_zero` are the fractions of valid members with positive, negative, and zero divergence. Signed agreement is `S = P_plus - P_minus`.

## High-agreement nodes

Dots in sign-agreement panels indicate `max(P_plus, P_minus) >= 0.80` at original network nodes.

## Leave-one-out similarity

For member `m`, the leave-one-out reference is the mean divergence field over the other 99 members. Pattern correlation is the Pearson correlation between original node values.

## Projection coefficient

`alpha_m = <D_m, D_LOO,m>/<D_LOO,m, D_LOO,m>`, using original finite node values.

## EOF variability

EOF diagnostics are computed from member anomaly matrices after removing the ensemble-mean node field. Missing values are filled with zero anomalies after centering.

## ERA5 comparison

ERA5 is processed with the same directed-adjacency convention, short-distance filtering, land/ocean domain filtering, and divergence normalization. ERA5 is one reanalysis network, so ensemble sign agreement and leave-one-out statistics are not defined for ERA5.

## Tau sensitivity

The same calculations and figures are repeated for tau_max = 5, 8, 10, and 15 days.

## Interpretation limits

Directed network divergence is a graph-theoretic source/sink imbalance in synchronized extreme-precipitation timing. It is not atmospheric mass divergence and does not prove causality.
