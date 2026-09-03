#!/usr/bin/env python
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from tqdm.auto import tqdm


ROOT = Path("/home/mircore/Desktop/era5_daily_1p5")
RAW_DIR = ROOT / "ERA5_reanalysis_weatherbench2_JJA_1p5deg/daily_jja_global_1p5"
CESM_EVENT_DIR = Path("/mnt/nas/home_aman/era5_daily_1p5/CESM_LENS_JJA_PRECT_3deg_event_series")
OUT_ROOT = ROOT / "ICV paper/results/ERA5_weatherbench2_global_3deg"
REGRID_FILE = OUT_ROOT / "regridded/ERA5_WB2_daily_precip_ZUV200_JJA_1981_2014_3deg_global.nc"
EVENT_DIR = OUT_ROOT / "event_series"
ES_DIR = OUT_ROOT / "corrected_ES"
NETWORK_DIR = OUT_ROOT / "pairwise_null_networks_era5"
LOG_DIR = OUT_ROOT / "logs"

for path in [REGRID_FILE.parent, EVENT_DIR, ES_DIR, NETWORK_DIR, LOG_DIR]:
    path.mkdir(parents=True, exist_ok=True)

START_YEAR = 1981
END_YEAR = 2014
SEASON_MONTHS = {6, 7, 8}
WET_DAY = 1.0
PERCENTILE = 95.0
MIN_EVENTS = 3
TAU_VALUES = np.array([3, 5, 8, 10, 15], dtype=np.float32)
N_SURROGATES = 500


def log(message: str) -> None:
    print(message, flush=True)


def load_cesm_target_grid() -> tuple[np.ndarray, np.ndarray]:
    path = CESM_EVENT_DIR / "member_001_p95_wetday_event_series_3deg_JJA.npz"
    with np.load(path, allow_pickle=True) as z:
        lat = np.asarray(z["latitude"], dtype=np.float32)
        lon = np.asarray(z["longitude"], dtype=np.float32)
    return np.array(sorted(np.unique(lat)), dtype=np.float32), np.array(sorted(np.unique(lon)), dtype=np.float32)


def source_files() -> list[Path]:
    files = sorted(RAW_DIR.glob("era5_wb2_daily_precip_ZUV200_*.nc"))
    selected = []
    for path in files:
        parts = path.stem.split("_")
        year = int(parts[-2])
        month = int(parts[-1])
        if START_YEAR <= year <= END_YEAR and month in SEASON_MONTHS:
            selected.append(path)
    if not selected:
        raise FileNotFoundError(f"No ERA5 WeatherBench2 JJA files found in {RAW_DIR}")
    return selected


def regrid_era5_to_cesm_grid() -> None:
    if REGRID_FILE.exists():
        with xr.open_dataset(REGRID_FILE) as ds:
            if "precip_mm_day" in ds and float(ds["lat"].min()) <= -90 and float(ds["lat"].max()) >= 90:
                log(f"[skip] regridded ERA5 exists: {REGRID_FILE}")
                return

    target_lat, target_lon = load_cesm_target_grid()
    files = source_files()
    log(f"[regrid] files={len(files)} -> CESM grid lat={target_lat.size}, lon={target_lon.size}")

    pieces = []
    for path in tqdm(files, desc="ERA5 WB2 monthly JJA bilinear to CESM 3deg"):
        with xr.open_dataset(path) as ds:
            ds = ds.rename({"latitude": "lat", "longitude": "lon"})
            if "TP_mm_day" in ds:
                precip = ds["TP_mm_day"].astype("float32")
            elif "TP_m" in ds:
                precip = (ds["TP_m"] * 1000.0).astype("float32")
            else:
                raise KeyError(f"{path} has neither TP_mm_day nor TP_m")
            precip = precip.rename("precip_mm_day")
            keep = xr.Dataset(
                {
                    "precip_mm_day": precip,
                    "Z200": ds["Z200"].astype("float32"),
                    "U200": ds["U200"].astype("float32"),
                    "V200": ds["V200"].astype("float32"),
                }
            )
            out = keep.interp(lat=target_lat.astype(float), lon=target_lon.astype(float), method="linear")
            pieces.append(out.load())

    combined = xr.concat(pieces, dim="time").sortby("time")
    combined["precip_mm_day"].attrs.update(units="mm/day", source_variable="TP_mm_day or TP_m*1000")
    combined["Z200"].attrs.update(units="m", note="WeatherBench2 ERA5 Z200 geopotential height")
    combined["U200"].attrs.update(units="m/s")
    combined["V200"].attrs.update(units="m/s")
    combined.attrs.update(
        source=str(RAW_DIR),
        method="Bilinear interpolation to the CESM-LENS 3-degree grid used by corrected event-synchronisation networks.",
        years=f"{START_YEAR}-{END_YEAR}",
        season="JJA",
    )
    encoding = {name: {"zlib": True, "complevel": 4, "dtype": "float32"} for name in combined.data_vars}
    combined.to_netcdf(REGRID_FILE, encoding=encoding)
    metadata = {
        "source_dir": str(RAW_DIR),
        "n_source_files": len(files),
        "time_start": str(combined.time.values[0])[:10],
        "time_end": str(combined.time.values[-1])[:10],
        "n_time": int(combined.sizes["time"]),
        "lat_min": float(combined.lat.min()),
        "lat_max": float(combined.lat.max()),
        "lon_min": float(combined.lon.min()),
        "lon_max": float(combined.lon.max()),
        "variables": list(combined.data_vars),
    }
    REGRID_FILE.with_suffix(".json").write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    log(f"[done] {REGRID_FILE}")


def event_start_from_extreme(extreme: np.ndarray) -> np.ndarray:
    prev = np.roll(extreme, 1, axis=0)
    prev[0] = False
    return extreme & (~prev)


def create_event_series() -> None:
    out = EVENT_DIR / "ERA5_WB2_p95_wetday_event_series_3deg_JJA_global.npz"
    if out.exists():
        with np.load(out, allow_pickle=True) as z:
            if int(z["event_count"].max()) > 0 and len(z["time_values"]) > 0:
                log(f"[skip] ERA5 event series exists: {out}")
                return

    with xr.open_dataset(REGRID_FILE) as ds:
        da = ds["precip_mm_day"].load()
    wet = da.where(da > WET_DAY)
    threshold = wet.quantile(PERCENTILE / 100.0, dim="time", skipna=True)
    extreme = ((da > threshold) & (da > WET_DAY)).fillna(False).values.astype(bool)
    starts = event_start_from_extreme(extreme)
    nt, ny, nx = starts.shape
    flat = starts.reshape(nt, ny * nx).T
    event_count = flat.sum(axis=1).astype(np.int32)
    max_events = int(event_count.max())
    event_times = np.full((flat.shape[0], max_events), np.nan, dtype=np.float32)
    for node in tqdm(range(flat.shape[0]), desc="Pack ERA5 event times"):
        idx = np.flatnonzero(flat[node])
        event_times[node, : idx.size] = idx.astype(np.float32)
    lat2d, lon2d = np.meshgrid(da["lat"].values.astype(np.float32), da["lon"].values.astype(np.float32), indexing="ij")
    np.savez_compressed(
        out,
        event_times=event_times,
        event_count=event_count,
        node_id=np.arange(flat.shape[0], dtype=np.int32),
        latitude=lat2d.ravel().astype(np.float32),
        longitude=lon2d.ravel().astype(np.float32),
        time_values=np.array([np.datetime_as_string(t, unit="D") for t in da["time"].values]),
        member_id=np.array("ERA5_WB2"),
        wet_day_threshold_mm_day=np.array(WET_DAY, dtype=np.float32),
        extreme_percentile=np.array(PERCENTILE, dtype=np.float32),
        source_regridded_file=np.array(str(REGRID_FILE)),
    )
    threshold.to_dataset(name="p95_threshold_mm_day").to_netcdf(EVENT_DIR / "ERA5_WB2_p95_threshold_3deg_JJA_global.nc")
    log(f"[done] {out} nodes={flat.shape[0]} retained>={MIN_EVENTS}: {int((event_count >= MIN_EVENTS).sum())} max_events={max_events}")


def compute_es_and_network() -> None:
    sys.path.insert(0, str(ROOT / "clean_regridding_workflow"))
    import run_multi_tau_corrected_es_10members as mt

    mt.CONFIG["members"] = ["ERA5_WB2"]
    mt.CONFIG["tau_values"] = TAU_VALUES
    mt.CONFIG["minimum_events_per_node"] = MIN_EVENTS
    mt.CONFIG["event_count_buffer"] = 20
    mt.CONFIG["null_percentiles"] = [99.0, 99.5]
    mt.CONFIG["n_surrogates"] = N_SURROGATES
    mt.CONFIG["n_jobs"] = 32
    mt.CONFIG["numba_threads"] = 32
    mt.CONFIG["event_dir"] = EVENT_DIR
    mt.CONFIG["es_output_dir"] = ES_DIR
    mt.CONFIG["network_output_dir"] = NETWORK_DIR
    mt.CONFIG["network_file_suffix"] = "ERA5_WB2_era5_null"
    mt.CONFIG["overwrite_es"] = False
    mt.CONFIG["overwrite_null_lookup"] = False
    mt.CONFIG["overwrite_networks"] = False

    mt.NULL_LOOKUP_FILE = NETWORK_DIR / "ERA5_WB2_tau03_05_08_10_15_pairwise_null_lookup_500surrogates.csv"
    mt.RUN_LOG_FILE = NETWORK_DIR / "ERA5_WB2_multi_tau_processing_log.csv"

    def era_event_file(member: str) -> Path:
        return EVENT_DIR / "ERA5_WB2_p95_wetday_event_series_3deg_JJA_global.npz"

    mt.event_file = era_event_file

    log("[ES] computing/reusing corrected multi-tau ES for ERA5 WeatherBench2")
    es_result = mt.compute_member_es("ERA5_WB2")
    log(str(es_result))
    log("[null] building/reusing ERA5-specific pairwise null lookup")
    lookup = mt.build_shared_null_lookup()
    net_result = mt.build_member_networks("ERA5_WB2", lookup)
    log(str(net_result))
    pd.DataFrame([es_result, net_result]).to_csv(NETWORK_DIR / "ERA5_WB2_run_log.csv", index=False)


def main() -> None:
    started = time.time()
    log(f"[start] ERA5 WeatherBench2 pipeline from {RAW_DIR}")
    regrid_era5_to_cesm_grid()
    create_event_series()
    compute_es_and_network()
    elapsed = (time.time() - started) / 60.0
    log(f"[complete] ERA5 WeatherBench2 corrected network pipeline finished in {elapsed:.1f} minutes")


if __name__ == "__main__":
    main()
