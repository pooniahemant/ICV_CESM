# Event-series generation

The authoritative CESM2 implementation is
`run_cesm_lens_3deg_pipeline.py`.  The 100-member orchestrator in the next
workflow stage imports its `make_target_grid`, `stage_regrid_member`, and
`stage_event_series_member` functions.  The executed member-001 notebook is
retained as directly inspectable evidence of the same preprocessing.

The implemented CESM2 method is:

- Input variable: daily `PRECT`, multiplied by 86,400,000 to obtain mm/day.
- Period and season: 1980–2014, June–August (3,220 time steps).
- Target grid: 3 degrees, latitude -90 to 90 and longitude 0 to 357; 61 × 120
  grid points before event-count filtering.
- Production regridding: the code first attempts periodic xESMF bilinear
  regridding and falls back to xarray linear interpolation.  The saved
  member-001 production NetCDF explicitly records `xarray linear interpolation
  fallback on regular lat-lon grid`; this is therefore the method documented
  for the completed run even though the filename ends in `_bilinear.nc`.
- Wet day: precipitation strictly greater than 1 mm/day.
- Extreme day: precipitation strictly greater than the local 95th percentile
  of wet days and strictly greater than 1 mm/day.
- Event series: a multi-day extreme spell is represented by its first day,
  implemented as `extreme_day & ~extreme_day.shift(time=1)`.
- Missing values: the percentile uses `skipna=True`; missing comparisons are
  false.  No precipitation values are imputed.
- Node ordering: latitude-major, longitude-minor C order.  `node_id` is the
  zero-based index in the flattened 61 × 120 grid and is never renumbered at
  this stage.
- Output: a NetCDF containing wet/extreme/event-start fields and an NPZ with
  padded `event_times`, `event_count`, `node_id`, coordinates, date strings,
  and threshold metadata.  Unused positions in `event_times` are NaN.

The authoritative ERA5 implementation is
`run_era5_weatherbench2_3deg_network.py`.  It reads WeatherBench2 precipitation
as `TP_mm_day`, or converts `TP_m` by multiplying by 1,000, and uses 1981–2014
JJA (3,128 time steps).  It interpolates linearly onto the exact CESM event-grid
coordinates and then applies the same wet-day, percentile, spell-start, node
ordering, and minimum-event rules.  Z200/U200/V200 are carried in the ERA5
regridded file but are not used to define the precipitation events.

The production scripts create output directories when imported and contain
machine-specific absolute paths.  Review the path block before execution.  Do
not run the remainder of `run_cesm_lens_3deg_pipeline.py` as the paper’s
multi-tau network build: its older single-tau stages are superseded by stages
02–04 in this repository.

