# Reproducibility guide

This repository preserves the actual production implementations and their
provenance.  The scripts contain the original workstation and NAS paths; change
only path/runtime settings when porting.  Scientific definitions should remain
unchanged.

## Mode A — Full reproduction

1. Place CESM2-LENS2 and ERA5 WeatherBench2 inputs as described in
   `DATA_REQUIREMENTS.md` and review `workflow/config.py` plus the path blocks
   in the copied production scripts.
2. Generate 3-degree JJA event series with
   `workflow/01_event_series/run_cesm_lens_3deg_pipeline.py` through its regrid
   and event functions.  The CESM 100-member driver calls these functions
   automatically.  Generate ERA5 events with
   `workflow/01_event_series/run_era5_weatherbench2_3deg_network.py`.
3. Compute CESM multi-tau ES using
   `workflow/02_event_synchronization/run_multi_tau_corrected_es_100members_orchestrator.py`.
   It imports `run_multi_tau_corrected_es_10members.py`; keep both files on the
   Python path.  Confirm every NPZ contains tau 3, 5, 8, 10, and 15 and both
   `Qij` and `qij`.
4. Run the final executed method notebook
   `workflow/03_null_models/05_BUILD_SHARED_500SURR_ES_ADJACENCIES_ONLY.ipynb`
   to create the shared 500-surrogate, 99.5th-percentile null lookups.  This
   notebook also performs final CESM thresholding; the copy in stage 04 is the
   same file.
5. Run the ERA5 production script to create/reuse its ES and null-network
   products.  The precise final sparse ERA5 repackaging script was not located;
   compare any reconstruction against the included final manifests and report.
6. Restore the derived figure tables or regenerate them from final adjacency
   products, then run the four analysis notebooks in README order.

Full ES and surrogate calculation is expensive: it builds dense pairwise
matrices for 100 members and many count-conditioned surrogate distributions.
Expect substantial CPU time, RAM, and storage.  Use a high-capacity work or NAS
directory, and do not direct these outputs into the Git checkout.

## Mode B — Figure-only reproduction

1. Obtain the derived-data bundle accompanying the paper, or make the final
   CESM2 and ERA5 network roots referenced by
   `workflow/provenance/manifests/` available.
2. Restore any Git-ignored `data/` and `cache/` assets in the four figure
   folders.  Existing metadata and `resolved_input_paths.csv` files document
   their source locations.
3. Run, in any order:
   - Figure 1: `Degree_analysis/01_degree_analysis.ipynb`
   - Figure 2: `Link_length_analysis/01_link_length_analysis.ipynb`
   - Figure 3: `CR_ratio_analysis/02_CR_ratio_analysis_publication_layout.ipynb`
   - Figure 4: `Directed_divergence_final/01_directed_divergence_final.ipynb`

This mode does not recompute precipitation events, Event Synchronization, or
surrogate thresholds.  It is the recommended route for verifying the paper’s
figures.

