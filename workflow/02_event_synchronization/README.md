# Multi-tau Event Synchronization

Use `run_multi_tau_corrected_es_10members.py` as the computational module and
`run_multi_tau_corrected_es_100members_orchestrator.py` as the CESM2 100-member
driver.  The module name is historical: the orchestrator changes its member
list to members 001–100.  The executed member-001 notebook records the
validated smoke run and exact formulas.

For each event pair, the local adaptive window is one half of the smaller
adjacent inter-event gap at each event.  A non-simultaneous pair is counted when

`0 < |dt| <= min(local_half_gap_i, local_half_gap_j, tau_max)`.

Simultaneous events contribute 0.5 in each direction.  All five caps are
computed together: `tau = 3, 5, 8, 10, 15` days.  Nodes with fewer than three
events are removed before matrix construction.  For event counts `Si` and
`Sj`, the saved quantities are:

- `Qij = (Cij + Cji) / sqrt(Si * Sj)` (symmetric), and
- `qij = (Cij - Cji) / sqrt(Si * Sj)` (antisymmetric).

The code iterates the upper triangle in `(i,j)` order.  If event `i` occurs
before event `j`, it increments `Cji`; consequently the stored `qij[i,j]` is
negative when `i` leads `j`.  Final directed construction therefore defines
`q_li = -qij`, where positive `q_li[i,j]` means `i -> j`.

Each member is saved as
`member_XXX_tau03_05_08_10_15_corrected_Cij_Cji_Qij_qij_ESij.npz`, containing
`Cij`, `Cji`, `ESij`, `ESji`, `Qij`, `qij`, tau values, event counts, original
node IDs, coordinates, validity mask, and dates.  Matrix ordering is the order
of the retained original node IDs in the member event file.

Numba parallelizes the outer node loop with 32 threads in the production
configuration.  The null calculation uses joblib’s `loky` backend separately.
The copied run log and summary in `../provenance/run_records/` demonstrate 100
completed CESM2 multi-tau products.

