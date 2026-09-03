# Statistically significant network construction

The final CESM2 implementation is the executed
`05_BUILD_SHARED_500SURR_ES_ADJACENCIES_ONLY.ipynb`, intentionally duplicated
from the null-model stage so each required workflow directory is self-contained.
It consumes the corrected multi-tau Qij/qij products and shared 500-surrogate
event-count lookup.

- Undirected: `Qij > Qij_p99p5`.  The diagonal is cleared, symmetry is enforced,
  and a binary SciPy CSR matrix is saved.
- Directed: `q_li = -q_stored` and `q_li > abs_qij_p99p5`.  A stored nonzero at
  row `i`, column `j` means node `i -> node j`.  The diagonal is cleared and a
  binary SciPy CSR matrix is saved.

CESM2 outputs are named `member_XXX_tauTT_A_undirected.npz` and
`member_XXX_tauTT_A_directed.npz`.  Each archive stores CSR arrays (`data`,
`indices`, `indptr`, `shape`) plus source, node-index, threshold, tau, and edge
metadata.  The completed production archive contains 100 members × 5 tau = 500
undirected and 500 directed matrices on a 6,722-node CESM2 common index.

`run_era5_weatherbench2_3deg_network.py` is the authoritative upstream ERA5
builder.  It saves dense multi-tau thresholded products and is the validated
source listed by the final ERA5 report.  The final NAS archive contains one
undirected and one directed sparse adjacency at each tau on 6,836 ERA5 nodes;
the final repackaging script itself was not found, so the report and manifests
are retained as provenance rather than reconstructing that missing code.

