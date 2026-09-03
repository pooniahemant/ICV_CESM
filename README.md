# Extreme-precipitation Event-Synchronization networks

This repository accompanies a study of internal variability in global
extreme-precipitation networks.  It preserves the production path from daily
precipitation to statistically significant directed and undirected networks,
together with the analysis folders used for Figures 1–4.  Large climate fields
and network archives are intentionally external.

## Workflow overview

```text
Daily precipitation
        ↓
Extreme-event series
        ↓
Event Synchronization
        ↓
Qij / qij
        ↓
Surrogate significance
        ↓
Undirected + directed networks
        ↓
Network metrics
        ↓
Figures 1–4
```

## Repository structure

- `workflow/` — authoritative production code, common-node metadata, execution
  records, and file-selection provenance.
- `Degree_analysis/` — degree-centrality calculations and Figure 1.
- `Link_length_analysis/` — link-distance calculations and Figure 2.
- `CR_ratio_analysis/` — connectivity-ratio calculations and Figure 3.
- `Directed_divergence_final/` — directed divergence/EOF analysis and Figure 4.

GitHub Actions runs `workflow/validate_repository.py`, a standard-library-only
structural check.  It validates notebooks, manifests, tau coverage, and node
ordering without downloading data or running scientific calculations.

## Step 1 — Generate event series

For CESM2, use
`workflow/01_event_series/run_cesm_lens_3deg_pipeline.py`; the 100-member
orchestrator in Step 2 calls its production regrid and event-series functions.
For ERA5, use
`workflow/01_event_series/run_era5_weatherbench2_3deg_network.py`.  Exact input
variables, periods, thresholds, missing-value behavior, node order, and output
formats are documented in `workflow/01_event_series/README.md`.

## Step 2 — Compute Event Synchronization

Run `workflow/02_event_synchronization/run_multi_tau_corrected_es_100members_orchestrator.py`
with `run_multi_tau_corrected_es_10members.py` in the same directory/import
path.  The historical module name reflects its initial batch size; the final
driver configured all 100 members.  It writes Cij/Cji, ESij/ESji, symmetric
Qij, and antisymmetric qij for tau = 3, 5, 8, 10, and 15 days.

## Step 3 — Generate null models

Use the executed production notebook
`workflow/03_null_models/05_BUILD_SHARED_500SURR_ES_ADJACENCIES_ONLY.ipynb`.
It implements the final count-conditioned shared null with 500 surrogates and
99.5th-percentile thresholds for Qij and absolute qij.  The separate ERA5
production driver is retained in stage 01 and its final execution evidence is
under `workflow/provenance/`.

## Step 4 — Construct significant networks

The same final CESM notebook is copied under
`workflow/04_network_construction/` because it applies the thresholds and saves
the final CSR adjacencies.  Undirected edges satisfy `Qij > Qij_p99p5`.
Directed edges satisfy `-qij[i,j] > abs_qij_p99p5`; row i, column j therefore
means `i -> j`.  Consult the stage README and manifests for exact filenames.

## Step 5 — Reproduce Figure 1

Run `Degree_analysis/01_degree_analysis.ipynb`.  It uses final undirected
adjacency products or the cached degree tables in that folder.

## Step 6 — Reproduce Figure 2

Run `Link_length_analysis/01_link_length_analysis.ipynb`.  The final publication
plot helper is `Link_length_analysis/plot_figure2_final.py`.

## Step 7 — Reproduce Figure 3

Run `CR_ratio_analysis/02_CR_ratio_analysis_publication_layout.ipynb`.  This is
the executed publication-layout version retained after the plotting cleanup.

## Step 8 — Reproduce Figure 4

Run `Directed_divergence_final/01_directed_divergence_final.ipynb`; its reusable
implementation is in `Directed_divergence_final/scripts/directed_divergence_final_workflow.py`.

## Data requirements

Raw CESM2-LENS2 and ERA5 fields, dense Qij/qij archives, null caches, and final
adjacency archives are not included.  See `DATA_REQUIREMENTS.md` for variables,
directory layouts, filenames, and external production paths.

## Computational requirements

The Event Synchronization and surrogate stages are computationally expensive
and were configured for 32 Numba threads/joblib workers.  They also require
large intermediate storage.  Adjust worker counts for the available machine
without changing scientific thresholds or formulas.

## Reproducing figures without recomputing networks

Use Mode B in `REPRODUCIBILITY.md`.  Restore the paper’s derived-data bundle
into the analysis `data/` and `cache/` locations, or mount the final network
products named by `workflow/provenance/manifests/`.  The plotting notebooks can
then reproduce Figures 1–4 without rerunning precipitation, ES, or null stages.

## Provenance and known uncertainty

`workflow/provenance/selected_files.csv` explains every selected implementation;
`candidate_audit.csv` records important historical alternatives.  The final
CESM builder is fully preserved and tied to completed manifests.  The final
sparse ERA5 repackaging script was not found in the searched project tree, so
the authoritative upstream ERA5 builder and final manifests/report are retained
and this gap is disclosed rather than replaced with newly invented code.

## Citation

Paper citation and DOI: **to be added upon publication**.

## License

License: **to be specified by the authors**.
