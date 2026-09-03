# Common node indices

Three levels of node metadata are retained without reordering:

- `CESM2_COMMON_NODE_INDEX.csv`: the 6,722-node intersection across all 100
  corrected CESM2 member products used for final CESM2 matrices.
- `ERA5_COMMON_NODE_INDEX.csv`: the 6,836 retained ERA5 nodes used for final
  ERA5 matrices.
- `common_node_index_CESM2_ERA5.csv`: the 6,638 node-ID intersection used by
  the cross-dataset figure analyses, preserving CESM2 order.
- `common_node_index_CESM2_ERA5_with_land_ocean.csv`: the same 6,638 rows with
  the existing land/ocean flags merged from the final directed-analysis node
  metadata.  CESM2 and ERA5 land flags agreed for every common row.

`matrix_index` is zero-based row/column position in the cross-dataset analysis
matrices; `node_id` is the unreordered original 61 × 120 grid identifier.
There are 1,988 land and 4,650 ocean common nodes.  `retained_land` and
`retained_ocean` reproduce the masks used by the directed-divergence analysis.

