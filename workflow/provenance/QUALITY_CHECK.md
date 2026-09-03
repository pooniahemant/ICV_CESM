# Final quality check

Validation performed on 3 September 2026.  No scientific computation was
rerun; checks were limited to metadata, manifests, source text, JSON parsing,
hashes, and copied-file comparisons.

- [x] `Degree_analysis` copied; it matches the source tree when Python bytecode
  caches are excluded.
- [x] `Directed_divergence_final` copied; it matches the source tree when
  Python bytecode caches are excluded.
- [x] `Link_length_analysis` present.
- [x] `CR_ratio_analysis` present.
- [x] CESM2 and ERA5 event-series workflows found and copied.
- [x] Corrected multi-tau Event Synchronization workflow found and copied.
- [x] Qij/qij saver found in the selected multi-tau module.
- [x] Tau 3, 5, 8, 10, and 15 are present in the production module, final
  notebook, and final manifests.
- [x] Final undirected Q and directed absolute-q null workflow found.
- [x] Final CESM2 network-construction workflow found.
- [x] ERA5 upstream construction workflow and completed products found; the
  standalone final sparse repackager remains unlocated and is disclosed.
- [x] CESM2 (6,722), ERA5 (6,836), and cross-dataset (6,638) common-node tables
  included without reordering.
- [x] Cross-dataset table includes exhaustive land/ocean metadata: 1,988 land
  and 4,650 ocean nodes.
- [x] CESM2 manifests contain 500 undirected and 500 directed matrices, with
  100 records at each of five tau values.
- [x] ERA5 manifests contain five undirected and five directed matrices, one at
  each tau.
- [x] All nine copied or figure-entry notebooks parse as valid notebook JSON and
  contain execution outputs.
- [x] Selected production script/notebook copies are SHA-256 byte-identical to
  their originals.
- [x] No NetCDF, NC4, Zarr, Qij/qij, adjacency, or null archive was copied into
  NPJ.
- [x] `README.md`, `REPRODUCIBILITY.md`, `DATA_REQUIREMENTS.md`,
  `requirements.txt`, `.gitignore`, configuration, stage READMEs, and provenance
  tables are present.
- [x] Local Git repository initialized on `main`; lightweight GitHub Actions
  validation added without any scientific recomputation.
- [x] Two `__pycache__` directories were moved to the desktop trash.  No
  scientific tables, caches needed for local figure reproduction, notebooks,
  or final figure files were removed.

Automated structural checks: **68/68 passed**.
