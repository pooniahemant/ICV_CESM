# Shared 500-surrogate null models

`05_BUILD_SHARED_500SURR_ES_ADJACENCIES_ONLY.ipynb` is the final executed CESM2
production notebook.  It was run on 1 September 2026 and its output paths and
counts match the final manifests and build report copied under
`../provenance/`.  The member-001 notebook is retained as the earlier executed
validation from which the null method was checked.

The implemented null model conditions on the unordered event-count pair
`(M,N)`.  For each surrogate, each node’s M or N event times are sampled
uniformly without replacement over the same seasonal time-index support and
sorted.  Thus the number of events and the number of available JJA time steps
are preserved; observed event timing, spell spacing, season-to-season counts,
and spatial dependence are not preserved.  Event Synchronization is then
recomputed with the same adaptive-window and tau rules.

Production settings are 500 surrogates and the 99.5th percentile.  Separate
thresholds are stored for symmetric `Qij` and `abs(qij)`, for every event-count
pair and each of the five tau values.  The final CESM2 notebook reuses rows from
the validated member-001 500-surrogate lookup and fills event-count pairs not
present there using deterministic SHA-256-derived seeds.  This is “shared”
because the resulting event-count-conditioned lookup is applied to all 100
members, not because event sequences are shuffled between ensemble members.

The ERA5 production script, copied in stages 01 and 04, invokes the same
multi-tau null functions with ERA5’s 3,128-step temporal support.  Its completed
lookup, final-null manifest, and build report provide the execution evidence.
The separate script that repackaged the validated dense ERA5 output into the
final sparse per-tau archive was not located; this uncertainty is recorded in
the provenance tables.

Null generation is CPU intensive.  The CESM2 final notebook uses 32 joblib
workers, processes missing count pairs in batches of 96, and caches lookup
tables and per-tau null arrays outside this Git repository.

