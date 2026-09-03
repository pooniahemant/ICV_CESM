#!/usr/bin/env python
"""Combined CESM-LENS 3-degree precipitation network pipeline.

This script consolidates the validated notebook workflow:
1. Regrid raw CESM PRECT to 3-degree JJA precipitation.
2. Convert precipitation to wet-day percentile event-start series.
3. Compute corrected event synchronization and save Cij/Cji/ESij/ESji/Qij/qij.
4. Build one shared pair-specific surrogate null lookup and undirected Qij networks.
5. Produce per-member and ensemble undirected-network diagnostics.

The default configuration processes members 001-010 and resumes from existing
outputs unless CONFIG["overwrite"] is set to True.
"""

from __future__ import annotations

import argparse
import json
import math
import time
import warnings
from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr
from numba import njit, prange, set_num_threads
from tqdm.auto import tqdm

try:
    import cartopy.crs as ccrs
    import cartopy.feature as cfeature

    CARTOPY_AVAILABLE = True
except Exception:
    CARTOPY_AVAILABLE = False

try:
    import xesmf as xe

    XESMF_AVAILABLE = True
except Exception:
    XESMF_AVAILABLE = False

try:
    from joblib import Parallel, delayed

    JOBLIB_AVAILABLE = True
except Exception:
    JOBLIB_AVAILABLE = False

warnings.filterwarnings("ignore", category=FutureWarning)


CONFIG = {
    "raw_root": Path("/home/mircore/Desktop/era5_daily_1p5/CESM_LENS/cesm2_lens_daily_prect_1980_2014/raw"),
    "nas_root": Path("/mnt/nas/home_aman/era5_daily_1p5"),
    "members": [f"member_{i:03d}" for i in range(1, 11)],
    "start_year": 1980,
    "end_year": 2014,
    "season_months": [6, 7, 8],
    "target_resolution_deg": 3.0,
    "variable": "PRECT",
    "unit_scale_to_mm_day": 86400000.0,
    "wet_day_threshold": 1.0,
    "extreme_percentile": 95.0,
    "minimum_events_per_node": 3,
    "tau_max_days": 10,
    "null_percentiles": [99.0, 99.5],
    "selected_percentile": 99.5,
    "n_surrogates": 500,
    "global_event_count_buffer": 20,
    "n_jobs": 32,
    "n_numba_threads": 32,
    "random_seed": 42,
    "matrix_dtype": "float32",
    "overwrite": False,
    "make_plots": True,
    "quick_plot_matrix_nodes": 250,
    "link_pdf_bins": 45,
    "link_pdf_min_km": 10.0,
    "link_pdf_max_km": 20050.0,
    "link_pdf_fit_lower_limits_km": [300.0, 400.0, 500.0, 600.0],
    "link_pdf_fit_upper_km": 2500.0,
    "earth_radius_km": 6371.0,
}


def configure_paths(config: dict) -> dict:
    root = Path(config["nas_root"])
    paths = {
        "regrid": root / "CESM_LENS_JJA_PRECT_3deg",
        "events": root / "CESM_LENS_JJA_PRECT_3deg_event_series",
        "es": root / "CESM_LENS_3deg_corrected_ES_Cij_Qij_qij",
        "null": root / "CESM_LENS_3deg_pairwise_null_networks",
        "ensemble": root / "CESM_LENS_3deg_pipeline_ensemble",
    }
    for key, path in paths.items():
        path.mkdir(parents=True, exist_ok=True)
        (path / "figures").mkdir(parents=True, exist_ok=True)
        if key == "ensemble":
            (path / "metrics").mkdir(parents=True, exist_ok=True)
    config["paths"] = paths
    return config


CONFIG = configure_paths(CONFIG)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--members", nargs="*", help="Members as 1 2 3 or member_001 member_002.")
    parser.add_argument("--all", action="store_true", help="Process all available member folders.")
    parser.add_argument("--smoke", action="store_true", help="Process member_001 only.")
    parser.add_argument("--overwrite", action="store_true", help="Overwrite completed outputs.")
    parser.add_argument("--no-plots", action="store_true", help="Skip plot generation.")
    parser.add_argument("--surrogates", type=int, help="Override number of surrogate pairs per event-count combination.")
    parser.add_argument("--jobs", type=int, help="Override joblib worker count.")
    return parser.parse_args()


def normalize_member(value: str | int) -> str:
    text = str(value)
    if text.startswith("member_"):
        return text
    return f"member_{int(text):03d}"


def apply_cli_overrides(config: dict, args: argparse.Namespace) -> dict:
    if args.all:
        config["members"] = discover_raw_members(config["raw_root"])
    elif args.smoke:
        config["members"] = ["member_001"]
    elif args.members:
        config["members"] = [normalize_member(v) for v in args.members]
    if args.overwrite:
        config["overwrite"] = True
    if args.no_plots:
        config["make_plots"] = False
    if args.surrogates is not None:
        config["n_surrogates"] = int(args.surrogates)
    if args.jobs is not None:
        config["n_jobs"] = int(args.jobs)
        config["n_numba_threads"] = int(args.jobs)
    return config


def discover_raw_members(raw_root: Path) -> list[str]:
    return sorted(p.name for p in Path(raw_root).glob("member_*") if p.is_dir())


def write_log(stage: str, records: list[dict], config: dict) -> None:
    if not records:
        return
    path = config["paths"]["ensemble"] / "metrics" / f"{stage}_log.csv"
    df = pd.DataFrame(records)
    if path.exists() and not config["overwrite"]:
        old = pd.read_csv(path)
        df = pd.concat([old, df], ignore_index=True)
        subset = [c for c in ["stage", "member", "output_file"] if c in df.columns]
        if subset:
            df = df.drop_duplicates(subset, keep="last")
    df.to_csv(path, index=False)
    print(f"[log] {stage}: {path}")


def member_raw_files(member: str, config: dict) -> list[Path]:
    files = sorted((Path(config["raw_root"]) / member).glob("*.nc"))
    if not files:
        raise FileNotFoundError(f"No raw NetCDF files found for {member}")
    return files


def regrid_output_path(member: str, config: dict) -> Path:
    return config["paths"]["regrid"] / f"{member}_PRECT_JJA_{config['start_year']}_{config['end_year']}_3deg_bilinear.nc"


def event_nc_path(member: str, config: dict) -> Path:
    p = int(config["extreme_percentile"])
    return config["paths"]["events"] / f"{member}_p{p}_wetday_event_series_3deg_JJA.nc"


def event_npz_path(member: str, config: dict) -> Path:
    p = int(config["extreme_percentile"])
    return config["paths"]["events"] / f"{member}_p{p}_wetday_event_series_3deg_JJA.npz"


def event_meta_path(member: str, config: dict) -> Path:
    p = int(config["extreme_percentile"])
    return config["paths"]["events"] / f"{member}_p{p}_node_metadata_3deg_JJA.csv"


def es_output_path(member: str, config: dict) -> Path:
    tau = int(config["tau_max_days"])
    return config["paths"]["es"] / f"{member}_tau{tau:02d}_corrected_Cij_Cji_Qij_qij_ESij.npz"


def null_lookup_path(member: str, config: dict) -> Path:
    tau = int(config["tau_max_days"])
    return config["paths"]["null"] / f"{member}_tau{tau:02d}_pairwise_null_threshold_lookup.csv"


def shared_null_lookup_path(tau_max: float, n_time: int, min_events: int, max_events: int, config: dict) -> Path:
    tau = int(tau_max)
    return config["paths"]["null"] / (
        f"shared_tau{tau:02d}_n{int(n_time)}_events{int(min_events):03d}to{int(max_events):03d}_"
        f"surrogates{int(config['n_surrogates'])}_null_threshold_lookup.csv"
    )


def shared_null_metadata_path(tau_max: float, config: dict) -> Path:
    tau = int(tau_max)
    return config["paths"]["null"] / f"shared_tau{tau:02d}_null_lookup_metadata.json"


def shared_null_comparison_path(tau_max: float, config: dict) -> Path:
    tau = int(tau_max)
    return config["paths"]["null"] / f"shared_tau{tau:02d}_vs_member_specific_lookup_comparison.csv"


def null_network_path(member: str, config: dict) -> Path:
    tau = int(config["tau_max_days"])
    return config["paths"]["null"] / f"{member}_tau{tau:02d}_pairwise_null_networks.npz"


def percentile_suffix(value: float) -> str:
    return str(float(value)).replace(".", "p")


def open_raw_member(member: str, config: dict) -> xr.Dataset:
    return xr.open_mfdataset(
        member_raw_files(member, config),
        combine="by_coords",
        chunks={"time": 365},
        engine="netcdf4",
        data_vars="minimal",
        coords="minimal",
        compat="override",
    )[[config["variable"]]]


def make_target_grid(config: dict) -> xr.Dataset:
    res = float(config["target_resolution_deg"])
    lat = np.round(np.arange(-90.0, 90.0 + res * 0.5, res), 8)
    lon = np.round(np.arange(0.0, 360.0, res), 8)
    return xr.Dataset({"lat": (["lat"], lat), "lon": (["lon"], lon)})


def select_jja(da: xr.DataArray, config: dict) -> xr.DataArray:
    da = da.sel(time=slice(f"{config['start_year']}-01-01", f"{config['end_year']}-12-31"))
    return da.where(da["time"].dt.month.isin(config["season_months"]), drop=True)


def regrid_to_3deg(da: xr.DataArray, target_grid: xr.Dataset) -> xr.DataArray:
    da = da.sortby("lat").sortby("lon")
    if XESMF_AVAILABLE:
        try:
            regridder = xe.Regridder(da.to_dataset(name="PRECT_mm_day"), target_grid, "bilinear", periodic=True, reuse_weights=False)
            out = regridder(da)
            out.attrs["regrid_method"] = "xESMF bilinear"
            return out
        except Exception as exc:
            print(f"[regrid] xESMF failed, using xarray linear fallback: {exc!r}")
    out = da.interp(lat=target_grid["lat"], lon=target_grid["lon"], method="linear")
    out.attrs["regrid_method"] = "xarray linear interpolation fallback"
    return out


def stage_regrid_member(member: str, config: dict, target_grid: xr.Dataset) -> dict:
    started = time.time()
    out_path = regrid_output_path(member, config)
    if out_path.exists() and not config["overwrite"]:
        return {"stage": "regrid", "member": member, "status": "skipped_exists", "output_file": str(out_path), "seconds": 0.0, "error": ""}
    try:
        ds = open_raw_member(member, config)
        da = (ds[config["variable"]] * config["unit_scale_to_mm_day"]).astype("float32")
        da.name = "PRECT_mm_day"
        da.attrs["units"] = "mm/day"
        da_jja = select_jja(da, config)
        out = regrid_to_3deg(da_jja, target_grid).transpose("time", "lat", "lon").astype("float32")
        enc = {"PRECT_mm_day": {"zlib": True, "complevel": 4, "dtype": "float32", "chunksizes": (min(92, out.sizes["time"]), out.sizes["lat"], out.sizes["lon"])}}
        out.to_dataset().to_netcdf(out_path, encoding=enc)
        ds.close()
        return {"stage": "regrid", "member": member, "status": "done", "output_file": str(out_path), "time_steps": out.sizes["time"], "nlat": out.sizes["lat"], "nlon": out.sizes["lon"], "seconds": round(time.time() - started, 2), "error": ""}
    except Exception as exc:
        return {"stage": "regrid", "member": member, "status": "failed", "output_file": str(out_path), "seconds": round(time.time() - started, 2), "error": repr(exc)}


def format_time_label(value) -> str:
    try:
        return pd.Timestamp(np.asarray(value).item()).strftime("%Y-%m-%d")
    except Exception:
        return str(np.asarray(value).item())[:10]


def event_start_to_padded_event_times(event_start: xr.DataArray) -> tuple[np.ndarray, np.ndarray]:
    arr = event_start.transpose("time", "lat", "lon").values.astype(bool)
    n_time, n_lat, n_lon = arr.shape
    flat = arr.reshape(n_time, n_lat * n_lon)
    event_count = flat.sum(axis=0).astype(np.int32)
    max_events = int(event_count.max()) if event_count.size else 0
    event_times = np.full((flat.shape[1], max_events), np.nan, dtype=np.float32)
    for node in range(flat.shape[1]):
        idx = np.flatnonzero(flat[:, node])
        if idx.size:
            event_times[node, : idx.size] = idx.astype(np.float32)
    return event_times, event_count


def make_node_metadata(lat: np.ndarray, lon: np.ndarray, event_count: np.ndarray, config: dict) -> pd.DataFrame:
    lon2d, lat2d = np.meshgrid(lon, lat)
    meta = pd.DataFrame({"node_id": np.arange(lat2d.size, dtype=np.int32), "lat": lat2d.ravel(), "lon": lon2d.ravel(), "event_count": event_count.astype(np.int32)})
    meta["retained_min_events"] = meta["event_count"] >= int(config["minimum_events_per_node"])
    return meta


def stage_event_series_member(member: str, config: dict) -> dict:
    started = time.time()
    nc_path = event_nc_path(member, config)
    npz_path = event_npz_path(member, config)
    meta_path = event_meta_path(member, config)
    if nc_path.exists() and npz_path.exists() and meta_path.exists() and not config["overwrite"]:
        return {"stage": "event_series", "member": member, "status": "skipped_exists", "output_file": str(npz_path), "seconds": 0.0, "error": ""}
    try:
        ds = xr.open_dataset(regrid_output_path(member, config), chunks={"time": -1})
        precip = ds["PRECT_mm_day"]
        wet = precip.where(precip > config["wet_day_threshold"])
        threshold = wet.chunk({"time": -1}).quantile(config["extreme_percentile"] / 100.0, dim="time", skipna=True).astype("float32")
        threshold.name = f"wet_day_p{int(config['extreme_percentile'])}_threshold"
        wet_day = (precip > config["wet_day_threshold"]).astype("uint8").compute()
        extreme_day = ((precip > config["wet_day_threshold"]) & (precip > threshold)).astype("uint8").compute()
        event_start = ((extreme_day.astype(bool)) & (~extreme_day.astype(bool).shift(time=1, fill_value=False))).astype("uint8").compute()
        event_count_grid = event_start.sum("time").astype("int32")
        event_times, event_count = event_start_to_padded_event_times(event_start)
        node_meta = make_node_metadata(event_start["lat"].values, event_start["lon"].values, event_count, config)
        out_ds = xr.Dataset(
            {
                "wet_day": wet_day,
                "extreme_day": extreme_day,
                "event_start": event_start,
                threshold.name: threshold.compute(),
                "event_count": event_count_grid,
                "event_frequency_per_jja_day": (event_count_grid / precip.sizes["time"]).astype("float32"),
            }
        )
        out_ds.to_netcdf(nc_path, encoding={name: {"zlib": True, "complevel": 4} for name in out_ds.data_vars})
        node_meta.to_csv(meta_path, index=False)
        np.savez_compressed(
            npz_path,
            event_times=event_times,
            event_count=event_count,
            node_id=node_meta["node_id"].values.astype(np.int32),
            latitude=node_meta["lat"].values.astype(np.float32),
            longitude=node_meta["lon"].values.astype(np.float32),
            time_values=np.array([format_time_label(v) for v in event_start["time"].values]),
            member_id=np.array(member),
            wet_day_threshold_mm_day=np.array(config["wet_day_threshold"], dtype=np.float32),
            extreme_percentile=np.array(config["extreme_percentile"], dtype=np.float32),
        )
        ds.close()
        return {"stage": "event_series", "member": member, "status": "done", "output_file": str(npz_path), "time_steps": event_start.sizes["time"], "nodes": int(event_count.size), "total_events": int(event_count.sum()), "seconds": round(time.time() - started, 2), "error": ""}
    except Exception as exc:
        return {"stage": "event_series", "member": member, "status": "failed", "output_file": str(npz_path), "seconds": round(time.time() - started, 2), "error": repr(exc)}


def filter_valid_event_payload(path: Path, config: dict) -> dict:
    z = np.load(path, allow_pickle=True)
    event_count = z["event_count"].astype(np.int32)
    mask = event_count >= int(config["minimum_events_per_node"])
    return {
        "event_times": z["event_times"].astype(np.float32)[mask],
        "event_count": event_count[mask],
        "node_id": z["node_id"].astype(np.int32)[mask],
        "latitude": z["latitude"].astype(np.float32)[mask],
        "longitude": z["longitude"].astype(np.float32)[mask],
        "valid_node_mask": mask,
        "time_values": z["time_values"],
    }


@njit(nogil=True)
def _local_half_gap(times, count, index):
    min_gap = 1.0e20
    if index > 0:
        gap = times[index] - times[index - 1]
        if gap < min_gap:
            min_gap = gap
    if index < count - 1:
        gap = times[index + 1] - times[index]
        if gap < min_gap:
            min_gap = gap
    if min_gap == 1.0e20:
        return 0.0
    return 0.5 * min_gap


@njit(nogil=True)
def _c_i_given_j_fast(times_i, count_i, times_j, count_j, tau_max):
    c = 0.0
    start_j = 0
    for ii in range(count_i):
        ti = times_i[ii]
        while start_j < count_j and times_j[start_j] < ti - tau_max:
            start_j += 1
        tau_i = _local_half_gap(times_i, count_i, ii)
        jj = start_j
        while jj < count_j and times_j[jj] <= ti:
            tj = times_j[jj]
            dt = ti - tj
            if dt == 0.0:
                c += 0.5
            elif dt > 0.0:
                tau_j = _local_half_gap(times_j, count_j, jj)
                allowed = tau_max
                if tau_i < allowed:
                    allowed = tau_i
                if tau_j < allowed:
                    allowed = tau_j
                if dt <= allowed:
                    c += 1.0
            jj += 1
    return c


@njit(nogil=True)
def _pair_es_values(times_i, times_j, tau_max):
    ci = times_i.shape[0]
    cj = times_j.shape[0]
    norm = np.sqrt(ci * cj)
    if ci == 0 or cj == 0 or norm <= 0:
        return 0.0, 0.0, 0.0, 0.0
    cij = _c_i_given_j_fast(times_i, ci, times_j, cj, tau_max)
    cji = _c_i_given_j_fast(times_j, cj, times_i, ci, tau_max)
    esij = cij / norm
    esji = cji / norm
    return esij, esji, esij + esji, esij - esji


@njit(parallel=True, nogil=True)
def corrected_es_matrices(event_times, event_count, tau_max):
    n_nodes = event_times.shape[0]
    Cij = np.zeros((n_nodes, n_nodes), dtype=np.float32)
    Cji = np.zeros((n_nodes, n_nodes), dtype=np.float32)
    ESij = np.zeros((n_nodes, n_nodes), dtype=np.float32)
    ESji = np.zeros((n_nodes, n_nodes), dtype=np.float32)
    Qij = np.zeros((n_nodes, n_nodes), dtype=np.float32)
    qij = np.zeros((n_nodes, n_nodes), dtype=np.float32)
    for i in prange(n_nodes - 1):
        ci = event_count[i]
        for j in range(i + 1, n_nodes):
            cj = event_count[j]
            norm = np.sqrt(ci * cj)
            if norm <= 0:
                continue
            cij = _c_i_given_j_fast(event_times[i], ci, event_times[j], cj, tau_max)
            cji = _c_i_given_j_fast(event_times[j], cj, event_times[i], ci, tau_max)
            esij = cij / norm
            esji = cji / norm
            qabs = esij + esji
            qsigned = esij - esji
            Cij[i, j] = cij
            Cji[i, j] = cji
            ESij[i, j] = esij
            ESji[i, j] = esji
            Qij[i, j] = qabs
            qij[i, j] = qsigned
            Cij[j, i] = cji
            Cji[j, i] = cij
            ESij[j, i] = esji
            ESji[j, i] = esij
            Qij[j, i] = qabs
            qij[j, i] = -qsigned
    return Cij, Cji, ESij, ESji, Qij, qij


def stage_es_member(member: str, config: dict) -> dict:
    started = time.time()
    out_path = es_output_path(member, config)
    if out_path.exists() and not config["overwrite"]:
        return {"stage": "corrected_es", "member": member, "status": "skipped_exists", "output_file": str(out_path), "seconds": 0.0, "error": ""}
    try:
        payload = filter_valid_event_payload(event_npz_path(member, config), config)
        event_times = np.ascontiguousarray(payload["event_times"])
        event_count = np.ascontiguousarray(payload["event_count"])
        if event_times.shape[0] >= 4:
            _ = corrected_es_matrices(event_times[:4], event_count[:4], float(config["tau_max_days"]))
        calc_started = time.time()
        Cij, Cji, ESij, ESji, Qij, qij = corrected_es_matrices(event_times, event_count, float(config["tau_max_days"]))
        calc_seconds = time.time() - calc_started
        for arr in [Cij, Cji, ESij, ESji, Qij, qij]:
            np.fill_diagonal(arr, 0.0)
        if float(np.max(np.abs(Qij - Qij.T))) > 1e-6:
            raise ValueError("Qij symmetry check failed")
        if float(np.max(np.abs(qij + qij.T))) > 1e-6:
            raise ValueError("qij antisymmetry check failed")
        np.savez_compressed(
            out_path,
            Cij=Cij.astype(config["matrix_dtype"]),
            Cji=Cji.astype(config["matrix_dtype"]),
            ESij=ESij.astype(config["matrix_dtype"]),
            ESji=ESji.astype(config["matrix_dtype"]),
            Qij=Qij.astype(config["matrix_dtype"]),
            qij=qij.astype(config["matrix_dtype"]),
            event_count=event_count.astype(np.int32),
            node_id=payload["node_id"].astype(np.int32),
            latitude=payload["latitude"].astype(np.float32),
            longitude=payload["longitude"].astype(np.float32),
            valid_node_mask=payload["valid_node_mask"].astype(bool),
            time_values=payload["time_values"],
            member_id=np.array(member),
            tau_max_days=np.array(config["tau_max_days"], dtype=np.float32),
        )
        return {"stage": "corrected_es", "member": member, "status": "done", "output_file": str(out_path), "nodes": int(event_count.size), "calc_seconds": round(calc_seconds, 2), "seconds": round(time.time() - started, 2), "error": ""}
    except Exception as exc:
        return {"stage": "corrected_es", "member": member, "status": "failed", "output_file": str(out_path), "seconds": round(time.time() - started, 2), "error": repr(exc)}


def compute_null_for_count_pair(li, lj, n_time, n_surrogates, percentiles, tau_max, seed):
    rng = np.random.default_rng(seed)
    esij_values = np.empty(n_surrogates, dtype=np.float32)
    esji_values = np.empty(n_surrogates, dtype=np.float32)
    q_values = np.empty(n_surrogates, dtype=np.float32)
    abs_q_values = np.empty(n_surrogates, dtype=np.float32)
    for r in range(n_surrogates):
        times_i = np.sort(rng.choice(n_time, size=int(li), replace=False)).astype(np.float32)
        times_j = np.sort(rng.choice(n_time, size=int(lj), replace=False)).astype(np.float32)
        esij, esji, q, signed_q = _pair_es_values(times_i, times_j, float(tau_max))
        esij_values[r] = esij
        esji_values[r] = esji
        q_values[r] = q
        abs_q_values[r] = abs(signed_q)
    row = {"li": int(li), "lj": int(lj), "n_time": int(n_time), "n_surrogates": int(n_surrogates), "tau_max_days": float(tau_max), "mean_null_Qij": float(np.mean(q_values)), "std_null_Qij": float(np.std(q_values))}
    for p in percentiles:
        suffix = percentile_suffix(p)
        row[f"ESij_p{suffix}"] = float(np.percentile(esij_values, p))
        row[f"ESji_p{suffix}"] = float(np.percentile(esji_values, p))
        row[f"Qij_p{suffix}"] = float(np.percentile(q_values, p))
        row[f"abs_qij_p{suffix}"] = float(np.percentile(abs_q_values, p))
    return row


def unique_event_count_pairs(event_count: np.ndarray, config: dict) -> list[tuple[int, int]]:
    counts = np.unique(event_count[event_count >= int(config["minimum_events_per_node"])])
    return [(int(li), int(lj)) for i, li in enumerate(counts) for lj in counts[i:]]


def global_event_count_inventory(members: list[str], config: dict) -> dict:
    rows = []
    time_lengths = {}
    time_reference = None
    min_events = int(config["minimum_events_per_node"])
    global_max = min_events
    for member in members:
        path = event_npz_path(member, config)
        if not path.exists():
            raise FileNotFoundError(f"Missing event-series file for shared null lookup: {path}")
        z = np.load(path, allow_pickle=True)
        time_values = np.asarray(z["time_values"])
        event_count = z["event_count"].astype(np.int32)
        retained = event_count[event_count >= min_events]
        if retained.size == 0:
            raise ValueError(f"No retained nodes with >= {min_events} events for {member}")
        time_lengths[member] = int(time_values.size)
        if time_reference is None:
            time_reference = time_values
        elif time_values.size != time_reference.size or np.any(time_values != time_reference):
            raise ValueError(f"Time axis mismatch detected for {member}; shared null lookup requires identical time axes.")
        member_min = int(retained.min())
        member_max = int(retained.max())
        global_max = max(global_max, member_max)
        rows.append(
            {
                "member": member,
                "time_steps": int(time_values.size),
                "retained_nodes": int(retained.size),
                "min_retained_events": member_min,
                "max_retained_events": member_max,
                "mean_retained_events": float(retained.mean()),
            }
        )
    buffered_max = min(int(time_reference.size), global_max + int(config.get("global_event_count_buffer", 0)))
    if buffered_max < global_max:
        raise ValueError("Buffered maximum event count exceeds available time axis.")
    inventory = pd.DataFrame(rows)
    inventory_path = config["paths"]["null"] / "shared_null_event_count_inventory.csv"
    inventory.to_csv(inventory_path, index=False)
    print(f"[shared-null] inventory saved: {inventory_path}")
    print(
        f"[shared-null] common time length={int(time_reference.size)}, "
        f"observed retained event-count range={min_events}..{global_max}, buffered max={buffered_max}"
    )
    return {
        "inventory": inventory,
        "n_time": int(time_reference.size),
        "min_events": min_events,
        "observed_max_events": int(global_max),
        "buffered_max_events": int(buffered_max),
    }


def full_event_count_pairs(min_events: int, max_events: int) -> list[tuple[int, int]]:
    return [(int(li), int(lj)) for li in range(int(min_events), int(max_events) + 1) for lj in range(int(li), int(max_events) + 1)]


def build_or_load_shared_null_lookup(members: list[str], config: dict, tau_max: float | None = None) -> pd.DataFrame:
    tau = float(config["tau_max_days"] if tau_max is None else tau_max)
    info = global_event_count_inventory(members, config)
    path = shared_null_lookup_path(tau, info["n_time"], info["min_events"], info["buffered_max_events"], config)
    if path.exists() and not config["overwrite"]:
        print(f"[shared-null] using existing lookup: {path}")
        return pd.read_csv(path)
    pairs = full_event_count_pairs(info["min_events"], info["buffered_max_events"])
    _ = _pair_es_values(np.array([1, 5, 9], dtype=np.float32), np.array([2, 6, 10], dtype=np.float32), tau)
    print(f"[shared-null] building {len(pairs)} count-pair thresholds at tau={tau:g} with {config['n_surrogates']} surrogates each")

    def task(item):
        idx, (li, lj) = item
        seed = int(config["random_seed"] + int(tau) * 1_000_003 + idx * 1009 + li * 37 + lj * 101)
        return compute_null_for_count_pair(li, lj, info["n_time"], int(config["n_surrogates"]), config["null_percentiles"], tau, seed)

    items = list(enumerate(pairs))
    if JOBLIB_AVAILABLE and int(config["n_jobs"]) != 1:
        rows = Parallel(n_jobs=int(config["n_jobs"]), prefer="threads")(delayed(task)(item) for item in tqdm(items, desc="shared null lookup"))
    else:
        rows = [task(item) for item in tqdm(items, desc="shared null lookup")]
    df = pd.DataFrame(rows).sort_values(["li", "lj"]).reset_index(drop=True)
    df.to_csv(path, index=False)
    metadata = {
        "lookup_path": str(path),
        "tau_max_days": tau,
        "n_time": info["n_time"],
        "minimum_events": info["min_events"],
        "observed_max_events": info["observed_max_events"],
        "buffered_max_events": info["buffered_max_events"],
        "global_event_count_buffer": int(config.get("global_event_count_buffer", 0)),
        "n_surrogates": int(config["n_surrogates"]),
        "null_percentiles": list(map(float, config["null_percentiles"])),
        "random_seed": int(config["random_seed"]),
        "lookup_mode": "shared_global_event_count_lookup",
    }
    shared_null_metadata_path(tau, config).write_text(json.dumps(metadata, indent=2))
    print(f"[shared-null] lookup saved: {path}")
    print(f"[shared-null] metadata saved: {shared_null_metadata_path(tau, config)}")
    return df


def compare_shared_lookup_to_member_specific(members: list[str], shared_lookup: pd.DataFrame, config: dict, tau_max: float | None = None) -> pd.DataFrame:
    tau = float(config["tau_max_days"] if tau_max is None else tau_max)
    comparison_rows = []
    shared = shared_lookup.set_index(["li", "lj"])
    columns = []
    for p in config["null_percentiles"]:
        suffix = percentile_suffix(p)
        columns.extend([f"ESij_p{suffix}", f"ESji_p{suffix}", f"Qij_p{suffix}"])
        if f"abs_qij_p{suffix}" in shared_lookup.columns:
            columns.append(f"abs_qij_p{suffix}")
    for member in members:
        old_path = null_lookup_path(member, config)
        if not old_path.exists():
            comparison_rows.append({"member": member, "old_lookup_path": str(old_path), "status": "missing_old_lookup"})
            continue
        old = pd.read_csv(old_path)
        old = old.set_index(["li", "lj"])
        common_index = old.index.intersection(shared.index)
        row = {
            "member": member,
            "old_lookup_path": str(old_path),
            "status": "compared",
            "n_common_count_pairs": int(len(common_index)),
        }
        max_any = np.nan
        for col in columns:
            if col in old.columns and col in shared.columns and len(common_index):
                diff = np.abs(old.loc[common_index, col].to_numpy(dtype=float) - shared.loc[common_index, col].to_numpy(dtype=float))
                value = float(np.nanmax(diff)) if diff.size else np.nan
                row[f"max_abs_diff_{col}"] = value
                max_any = value if not np.isfinite(max_any) else max(max_any, value)
        row["max_abs_diff_any_compared_threshold"] = max_any
        comparison_rows.append(row)
    out = pd.DataFrame(comparison_rows)
    out_path = shared_null_comparison_path(tau, config)
    out.to_csv(out_path, index=False)
    if "max_abs_diff_any_compared_threshold" in out:
        finite = out["max_abs_diff_any_compared_threshold"].dropna()
        if not finite.empty:
            print(f"[shared-null] max absolute difference vs old member-specific lookup: {finite.max():.6g}")
    print(f"[shared-null] comparison saved: {out_path}")
    print("[shared-null] old member-specific lookup files are retained but ignored by new network generation.")
    return out


def lookup_grid(df: pd.DataFrame, col: str) -> np.ndarray:
    max_count = int(max(df["li"].max(), df["lj"].max()))
    grid = np.full((max_count + 1, max_count + 1), np.nan, dtype=np.float32)
    for row in df.itertuples(index=False):
        li = int(row.li)
        lj = int(row.lj)
        value = np.float32(getattr(row, col))
        grid[li, lj] = value
        grid[lj, li] = value
    return grid


@njit(parallel=True, nogil=True)
def apply_q_threshold(Qij, event_count, Qcrit):
    n = Qij.shape[0]
    A = np.zeros((n, n), dtype=np.uint8)
    T = np.zeros((n, n), dtype=np.float32)
    for i in prange(n - 1):
        li = event_count[i]
        for j in range(i + 1, n):
            lj = event_count[j]
            threshold = Qcrit[li, lj]
            T[i, j] = threshold
            T[j, i] = threshold
            if Qij[i, j] > threshold:
                A[i, j] = 1
                A[j, i] = 1
    return A, T


def null_network_is_current(path: Path, shared_lookup_path_value: Path, config: dict) -> bool:
    if not path.exists():
        return False
    try:
        z = np.load(path, allow_pickle=True)
        if "lookup_mode" not in z.files or str(np.asarray(z["lookup_mode"]).item()) != "shared_global_event_count_lookup":
            return False
        if "shared_lookup_path" not in z.files or str(np.asarray(z["shared_lookup_path"]).item()) != str(shared_lookup_path_value):
            return False
        if "n_surrogates" not in z.files or int(np.asarray(z["n_surrogates"]).item()) != int(config["n_surrogates"]):
            return False
        if "global_event_count_buffer" not in z.files or int(np.asarray(z["global_event_count_buffer"]).item()) != int(config.get("global_event_count_buffer", 0)):
            return False
        suffix = percentile_suffix(config["selected_percentile"])
        if f"A_undirected_Q_p{suffix}" not in z.files:
            return False
        return True
    except Exception:
        return False


def stage_null_network_member(member: str, config: dict, shared_lookup: pd.DataFrame | None = None, shared_lookup_path_value: Path | None = None) -> dict:
    started = time.time()
    out_path = null_network_path(member, config)
    if shared_lookup is None:
        shared_lookup = build_or_load_shared_null_lookup(config["members"], config)
    if shared_lookup_path_value is None:
        n_time = int(shared_lookup["n_time"].iloc[0])
        max_count = int(max(shared_lookup["li"].max(), shared_lookup["lj"].max()))
        shared_lookup_path_value = shared_null_lookup_path(float(config["tau_max_days"]), n_time, int(config["minimum_events_per_node"]), max_count, config)
    if out_path.exists() and not config["overwrite"] and null_network_is_current(out_path, shared_lookup_path_value, config):
        return {"stage": "null_network", "member": member, "status": "skipped_shared_exists", "output_file": str(out_path), "seconds": 0.0, "error": ""}
    try:
        obs = np.load(es_output_path(member, config), allow_pickle=True)
        event_count = obs["event_count"].astype(np.int32)
        lookup = shared_lookup
        arrays = {}
        summary = []
        for p in config["null_percentiles"]:
            suffix = percentile_suffix(p)
            grid = lookup_grid(lookup, f"Qij_p{suffix}")
            if int(event_count.max()) >= grid.shape[0]:
                raise ValueError(f"Shared lookup does not cover observed max event count {int(event_count.max())} for {member}")
            A, T = apply_q_threshold(obs["Qij"].astype(np.float32), event_count, grid)
            if int(np.diag(A).sum()) != 0 or int(np.abs(A.astype(np.int16) - A.T.astype(np.int16)).max()) != 0:
                raise ValueError("Null Q adjacency validation failed")
            arrays[f"A_undirected_Q_p{suffix}"] = A
            arrays[f"threshold_Qij_p{suffix}"] = T
            edges = int(np.triu(A, 1).sum())
            possible = A.shape[0] * (A.shape[0] - 1) // 2
            summary.append({"member": member, "tau_max_days": config["tau_max_days"], "null_percentile": p, "nodes": A.shape[0], "undirected_Q_edges": edges, "undirected_Q_density": edges / possible})
        np.savez_compressed(
            out_path,
            **arrays,
            event_count=event_count,
            node_id=obs["node_id"].astype(np.int32),
            latitude=obs["latitude"].astype(np.float32),
            longitude=obs["longitude"].astype(np.float32),
            member_id=np.array(member),
            tau_max_days=np.array(config["tau_max_days"], dtype=np.float32),
            null_percentiles=np.array(config["null_percentiles"], dtype=np.float32),
            n_surrogates=np.array(config["n_surrogates"], dtype=np.int32),
            lookup_mode=np.array("shared_global_event_count_lookup"),
            shared_lookup_path=np.array(str(shared_lookup_path_value)),
            global_event_count_buffer=np.array(config.get("global_event_count_buffer", 0), dtype=np.int32),
            shared_lookup_min_events=np.array(int(shared_lookup["li"].min()), dtype=np.int32),
            shared_lookup_max_events=np.array(int(max(shared_lookup["li"].max(), shared_lookup["lj"].max())), dtype=np.int32),
        )
        pd.DataFrame(summary).to_csv(config["paths"]["null"] / f"{member}_tau{int(config['tau_max_days']):02d}_null_network_summary.csv", index=False)
        return {"stage": "null_network", "member": member, "status": "done", "output_file": str(out_path), "nodes": int(event_count.size), "seconds": round(time.time() - started, 2), "error": ""}
    except Exception as exc:
        return {"stage": "null_network", "member": member, "status": "failed", "output_file": str(out_path), "seconds": round(time.time() - started, 2), "error": repr(exc)}


def haversine_pair_distances(lat1, lon1, lat2, lon2, config: dict) -> np.ndarray:
    radius = float(config["earth_radius_km"])
    phi1 = np.deg2rad(lat1)
    phi2 = np.deg2rad(lat2)
    dphi = phi2 - phi1
    dlon = np.deg2rad(lon2 - lon1)
    dlon = (dlon + np.pi) % (2 * np.pi) - np.pi
    a = np.sin(dphi / 2.0) ** 2 + np.cos(phi1) * np.cos(phi2) * np.sin(dlon / 2.0) ** 2
    return 2.0 * radius * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))


def grid_from_nodes(values: np.ndarray, lat: np.ndarray, lon: np.ndarray) -> xr.DataArray:
    unique_lat = np.unique(lat)
    unique_lon = np.unique(lon)
    out = np.full((unique_lat.size, unique_lon.size), np.nan, dtype=np.float32)
    lat_index = {float(v): i for i, v in enumerate(unique_lat)}
    lon_index = {float(v): i for i, v in enumerate(unique_lon)}
    for value, la, lo in zip(values, lat, lon):
        out[lat_index[float(la)], lon_index[float(lo)]] = value
    return xr.DataArray(out, coords={"lat": unique_lat, "lon": unique_lon}, dims=("lat", "lon"))


def plot_map(da: xr.DataArray, title: str, out_path: Path, cmap: str = "YlOrRd", cbar_label: str = "") -> None:
    if not CONFIG["make_plots"]:
        return
    if CARTOPY_AVAILABLE:
        fig, ax = plt.subplots(figsize=(12, 5), subplot_kw={"projection": ccrs.PlateCarree()})
        mesh = da.plot.pcolormesh(ax=ax, x="lon", y="lat", transform=ccrs.PlateCarree(), add_colorbar=False, cmap=cmap)
        ax.coastlines(linewidth=0.7)
        ax.add_feature(cfeature.BORDERS, linewidth=0.25)
        gl = ax.gridlines(draw_labels=True, linewidth=0.25, alpha=0.5)
        gl.top_labels = False
        gl.right_labels = False
    else:
        fig, ax = plt.subplots(figsize=(12, 5))
        mesh = da.plot.pcolormesh(ax=ax, x="lon", y="lat", add_colorbar=False, cmap=cmap)
    fig.colorbar(mesh, ax=ax, orientation="horizontal", pad=0.07, label=cbar_label)
    ax.set_title(title)
    fig.savefig(out_path, dpi=250, bbox_inches="tight")
    plt.close(fig)


def load_null_payload(member: str, config: dict) -> dict:
    z = np.load(null_network_path(member, config), allow_pickle=True)
    return {key: z[key] for key in z.files}


def member_degree_outputs(member: str, config: dict) -> dict:
    payload = load_null_payload(member, config)
    suffix = percentile_suffix(config["selected_percentile"])
    A = payload[f"A_undirected_Q_p{suffix}"].astype(np.uint8)
    lat = payload["latitude"].astype(np.float32)
    lon = payload["longitude"].astype(np.float32)
    degree = A.sum(axis=1).astype(np.float32)
    degree_coslat = degree * np.cos(np.deg2rad(lat)).astype(np.float32)
    degree_map = grid_from_nodes(degree, lat, lon)
    degree_coslat_map = grid_from_nodes(degree_coslat, lat, lon)
    out_nc = config["paths"]["ensemble"] / "metrics" / f"{member}_degree_maps_tau{int(config['tau_max_days']):02d}_p{suffix}.nc"
    xr.Dataset({"degree": degree_map, "degree_coslat": degree_coslat_map}).to_netcdf(out_nc)
    figdir = config["paths"]["ensemble"] / "figures"
    plot_map(degree_map, f"{member}: undirected Qij degree", figdir / f"{member}_degree_Qij.png", "YlOrRd", "Degree")
    plot_map(degree_coslat_map, f"{member}: degree x cos(latitude)", figdir / f"{member}_degree_coslat_Qij.png", "YlOrRd", "Degree x cos(latitude)")
    return {"member": member, "degree_map": degree_map, "degree_coslat_map": degree_coslat_map, "degree_nc": str(out_nc), "edges": int(np.triu(A, 1).sum())}


def link_distances_from_adjacency(A: np.ndarray, lat: np.ndarray, lon: np.ndarray, config: dict) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    rows, cols = np.triu_indices(A.shape[0], k=1)
    mask = A[rows, cols] > 0
    i = rows[mask]
    j = cols[mask]
    distances = haversine_pair_distances(lat[i], lon[i], lat[j], lon[j], config).astype(np.float32)
    return distances, i.astype(np.int32), j.astype(np.int32)


def pdf_from_distances(distances: np.ndarray, config: dict) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    edges = np.logspace(np.log10(config["link_pdf_min_km"]), np.log10(config["link_pdf_max_km"]), int(config["link_pdf_bins"]) + 1)
    centers = np.sqrt(edges[:-1] * edges[1:])
    widths = np.diff(edges)
    counts, _ = np.histogram(distances, bins=edges)
    pdf = counts.astype(np.float64) / (distances.size * widths)
    pdf[counts == 0] = np.nan
    return edges, centers, widths, pdf


def fit_power_law(centers: np.ndarray, pdf: np.ndarray, fit_min: float, fit_max: float) -> dict:
    mask = np.isfinite(pdf) & (pdf > 0) & (centers >= fit_min) & (centers <= fit_max)
    if mask.sum() < 3:
        return {"alpha": np.nan, "intercept": np.nan, "r2": np.nan, "rmse": np.nan, "n_fit_bins": int(mask.sum())}
    x = np.log10(centers[mask])
    y = np.log10(pdf[mask])
    slope, intercept = np.polyfit(x, y, 1)
    yhat = slope * x + intercept
    residual = y - yhat
    ss_res = float(np.sum(residual**2))
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    return {"alpha": float(-slope), "intercept": float(intercept), "r2": 1 - ss_res / ss_tot if ss_tot else np.nan, "rmse": float(np.sqrt(np.mean(residual**2))), "n_fit_bins": int(mask.sum())}


def node_mean_link_distance(A: np.ndarray, lat: np.ndarray, lon: np.ndarray, config: dict) -> np.ndarray:
    distances, i, j = link_distances_from_adjacency(A, lat, lon, config)
    distance_sum = np.zeros(A.shape[0], dtype=np.float64)
    link_count = np.zeros(A.shape[0], dtype=np.int32)
    np.add.at(distance_sum, i, distances)
    np.add.at(distance_sum, j, distances)
    np.add.at(link_count, i, 1)
    np.add.at(link_count, j, 1)
    out = np.full(A.shape[0], np.nan, dtype=np.float32)
    valid = link_count > 0
    out[valid] = (distance_sum[valid] / link_count[valid]).astype(np.float32)
    return out


def plot_link_pdf(centers: np.ndarray, mean_pdf: np.ndarray, p05: np.ndarray, p95: np.ndarray, fit: dict, out_path: Path, title: str, config: dict) -> None:
    if not config["make_plots"]:
        return
    curve = 10 ** (fit["intercept"] - fit["alpha"] * np.log10(centers))
    fig, ax = plt.subplots(figsize=(8.5, 5.6))
    ax.vlines(centers, p05, p95, color="0.65", linewidth=1.2, label="Ensemble spread")
    ax.scatter(centers, mean_pdf, facecolors="white", edgecolors="tab:red", s=48, linewidths=1.5, label="Corrected PDF")
    ax.plot(centers, curve, "--", color="black", linewidth=1.5, alpha=0.45, label="Power-law fit")
    mask = (centers >= min(config["link_pdf_fit_lower_limits_km"])) & (centers <= config["link_pdf_fit_upper_km"])
    ax.plot(centers[mask], curve[mask], "--", color="black", linewidth=2.7)
    ax.axvline(2500, color="magenta", linestyle="--", linewidth=1.5)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(config["link_pdf_min_km"], config["link_pdf_max_km"])
    finite = mean_pdf[np.isfinite(mean_pdf) & (mean_pdf > 0)]
    if finite.size:
        ax.set_ylim(max(finite.min() / 5, 1e-8), finite.max() * 4)
    ax.set_xticks([10, 100, 300, 500, 1000, 2500, 10000])
    ax.set_xticklabels(["10", "100", "300", "500", "1000", "2500", "10000"])
    ax.set_xlabel("Geographical link distance [km]")
    ax.set_ylabel("Probability density")
    ax.set_title(title)
    ax.grid(True, which="both", linewidth=0.25, alpha=0.35)
    ax.legend(frameon=False, loc="upper right")
    fig.savefig(out_path.with_suffix(".png"), dpi=300, bbox_inches="tight")
    fig.savefig(out_path.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)


def plot_single_member_link_pdf(centers: np.ndarray, pdf: np.ndarray, fit: dict, out_path: Path, title: str, config: dict) -> None:
    if not config["make_plots"]:
        return
    curve = 10 ** (fit["intercept"] - fit["alpha"] * np.log10(centers))
    fig, ax = plt.subplots(figsize=(8.5, 5.6))
    ax.scatter(centers, pdf, facecolors="white", edgecolors="tab:red", s=48, linewidths=1.5, label="Corrected PDF")
    ax.plot(centers, curve, "--", color="black", linewidth=1.5, alpha=0.45, label="Power-law fit")
    mask = (centers >= min(config["link_pdf_fit_lower_limits_km"])) & (centers <= config["link_pdf_fit_upper_km"])
    ax.plot(centers[mask], curve[mask], "--", color="black", linewidth=2.7)
    ax.axvline(2500, color="magenta", linestyle="--", linewidth=1.5)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(config["link_pdf_min_km"], config["link_pdf_max_km"])
    finite = pdf[np.isfinite(pdf) & (pdf > 0)]
    if finite.size:
        ax.set_ylim(max(finite.min() / 5, 1e-8), finite.max() * 4)
    ax.set_xticks([10, 100, 300, 500, 1000, 2500, 10000])
    ax.set_xticklabels(["10", "100", "300", "500", "1000", "2500", "10000"])
    ax.set_xlabel("Geographical link distance [km]")
    ax.set_ylabel("Probability density")
    ax.set_title(title)
    ax.grid(True, which="both", linewidth=0.25, alpha=0.35)
    ax.legend(frameon=False, loc="upper right")
    fig.savefig(out_path.with_suffix(".png"), dpi=300, bbox_inches="tight")
    fig.savefig(out_path.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)


def plot_ensemble_degree_maps(degree_stack: xr.DataArray, coslat_stack: xr.DataArray, config: dict) -> None:
    mean_degree = degree_stack.mean("member", skipna=True)
    std_degree = degree_stack.std("member", skipna=True)
    mean_coslat = coslat_stack.mean("member", skipna=True)
    std_coslat = coslat_stack.std("member", skipna=True)
    ds = xr.Dataset({"mean_degree": mean_degree, "std_degree": std_degree, "mean_degree_coslat": mean_coslat, "std_degree_coslat": std_coslat})
    ds.to_netcdf(config["paths"]["ensemble"] / "metrics" / "ensemble_degree_maps.nc")
    if not config["make_plots"]:
        return
    figdir = config["paths"]["ensemble"] / "figures"
    for name, da, label in [
        ("ensemble_mean_degree", mean_degree, "Mean degree"),
        ("ensemble_std_degree", std_degree, "Degree std"),
        ("ensemble_mean_degree_coslat", mean_coslat, "Mean degree x cos(lat)"),
        ("ensemble_std_degree_coslat", std_coslat, "Std degree x cos(lat)"),
    ]:
        plot_map(da, name.replace("_", " ").title(), figdir / f"{name}.png", "YlOrRd", label)


def plot_node_mean_distance_3panel(member_maps: list[xr.DataArray], members: list[str], config: dict) -> None:
    if not member_maps:
        return
    stack = xr.concat(member_maps, dim=pd.Index(members, name="member"))
    ens = stack.mean("member", skipna=True)
    zonal = ens.mean("lon", skipna=True)
    zonal_member = stack.mean("lon", skipna=True)
    merid = ens.mean("lat", skipna=True)
    merid_member = stack.mean("lat", skipna=True)
    ds = xr.Dataset({
        "ensemble_mean_node_mean_link_distance": ens,
        "zonal_of_ensemble_mean": zonal,
        "memberwise_zonal_mean": zonal_member.mean("member", skipna=True),
        "memberwise_zonal_p05": zonal_member.quantile(0.05, dim="member", skipna=True).drop_vars("quantile", errors="ignore"),
        "memberwise_zonal_p95": zonal_member.quantile(0.95, dim="member", skipna=True).drop_vars("quantile", errors="ignore"),
        "meridional_of_ensemble_mean": merid,
        "memberwise_meridional_mean": merid_member.mean("member", skipna=True),
        "memberwise_meridional_p05": merid_member.quantile(0.05, dim="member", skipna=True).drop_vars("quantile", errors="ignore"),
        "memberwise_meridional_p95": merid_member.quantile(0.95, dim="member", skipna=True).drop_vars("quantile", errors="ignore"),
    })
    ds.to_netcdf(config["paths"]["ensemble"] / "metrics" / "ensemble_node_mean_link_distance.nc")
    if not config["make_plots"]:
        return
    figdir = config["paths"]["ensemble"] / "figures"
    plot_map(ens, "Ensemble Mean Node Link Distance", figdir / "ensemble_node_mean_link_distance_map_only.png", "Greens", "km")

    plot_ens = ens.copy()
    plot_ens = plot_ens.assign_coords(lon=(((plot_ens["lon"] + 180) % 360) - 180)).sortby("lon")
    plot_merid = ds["meridional_of_ensemble_mean"].copy()
    plot_merid = plot_merid.assign_coords(lon=(((plot_merid["lon"] + 180) % 360) - 180)).sortby("lon")
    plot_merid_member = ds["memberwise_meridional_mean"].copy()
    plot_merid_member = plot_merid_member.assign_coords(lon=(((plot_merid_member["lon"] + 180) % 360) - 180)).sortby("lon")
    plot_merid_p05 = ds["memberwise_meridional_p05"].copy()
    plot_merid_p05 = plot_merid_p05.assign_coords(lon=(((plot_merid_p05["lon"] + 180) % 360) - 180)).sortby("lon")
    plot_merid_p95 = ds["memberwise_meridional_p95"].copy()
    plot_merid_p95 = plot_merid_p95.assign_coords(lon=(((plot_merid_p95["lon"] + 180) % 360) - 180)).sortby("lon")

    fig = plt.figure(figsize=(13.5, 8.5))
    gs = fig.add_gridspec(
        2,
        2,
        width_ratios=(4.7, 1.25),
        height_ratios=(3.4, 1.35),
        left=0.08,
        right=0.95,
        bottom=0.10,
        top=0.93,
        wspace=0.08,
        hspace=0.18,
    )
    levels = np.arange(0, 12000 + 1000, 1000)
    if CARTOPY_AVAILABLE:
        ax_map = fig.add_subplot(gs[0, 0], projection=ccrs.PlateCarree())
        mesh = ax_map.contourf(
            plot_ens["lon"],
            plot_ens["lat"],
            plot_ens,
            levels=levels,
            cmap="Greens",
            extend="max",
            transform=ccrs.PlateCarree(),
        )
        ax_map.coastlines(linewidth=0.7)
        ax_map.add_feature(cfeature.BORDERS, linewidth=0.25)
        gl = ax_map.gridlines(draw_labels=True, linewidth=0.25, alpha=0.45)
        gl.top_labels = False
        gl.right_labels = False
        ax_map.set_global()
    else:
        ax_map = fig.add_subplot(gs[0, 0])
        mesh = ax_map.contourf(plot_ens["lon"], plot_ens["lat"], plot_ens, levels=levels, cmap="Greens", extend="max")
        ax_map.set_xlabel("Longitude")
        ax_map.set_ylabel("Latitude")
    ax_map.set_title("(a) Ensemble mean node link distance", loc="left", fontsize=11)
    cbar = fig.colorbar(mesh, ax=ax_map, orientation="vertical", fraction=0.035, pad=0.02)
    cbar.set_label("Distance [km]")

    ax_zonal = fig.add_subplot(gs[0, 1])
    lat_values = ds["zonal_of_ensemble_mean"]["lat"].values
    ax_zonal.fill_betweenx(
        lat_values,
        ds["memberwise_zonal_p05"].values,
        ds["memberwise_zonal_p95"].values,
        color="lightcoral",
        alpha=0.30,
        linewidth=0,
        label="5th-95th spread",
    )
    ax_zonal.plot(ds["zonal_of_ensemble_mean"].values, lat_values, color="black", linewidth=1.8, label="zonal of ensemble mean")
    ax_zonal.plot(ds["memberwise_zonal_mean"].values, lat_values, color="red", linewidth=1.4, label="mean of member zonals")
    ax_zonal.set_ylim(-90, 90)
    ax_zonal.set_yticks([-90, -45, 0, 45, 90])
    ax_zonal.set_yticklabels(["90S", "45S", "0", "45N", "90N"])
    ax_zonal.set_xlabel("Distance [km]")
    ax_zonal.set_title("(b) Zonal profile", loc="left", fontsize=11)
    ax_zonal.grid(True, linewidth=0.3, alpha=0.45)
    ax_zonal.legend(frameon=False, fontsize=7, loc="lower right")

    ax_lon = fig.add_subplot(gs[1, 0])
    lon_values = plot_merid["lon"].values
    ax_lon.fill_between(
        lon_values,
        plot_merid_p05.values,
        plot_merid_p95.values,
        color="lightcoral",
        alpha=0.30,
        linewidth=0,
        label="5th-95th spread",
    )
    ax_lon.plot(lon_values, plot_merid.values, color="black", linewidth=1.8, label="longitude of ensemble mean")
    ax_lon.plot(lon_values, plot_merid_member.values, color="red", linewidth=1.4, label="mean of member longitudes")
    ax_lon.set_xlim(-180, 180)
    ax_lon.set_xticks([-180, -90, 0, 90, 180])
    ax_lon.set_xticklabels(["180W", "90W", "0", "90E", "180E"])
    ax_lon.set_ylabel("Distance [km]")
    ax_lon.set_xlabel("Longitude")
    ax_lon.set_title("(c) Meridional/longitude profile", loc="left", fontsize=11)
    ax_lon.grid(True, linewidth=0.3, alpha=0.45)
    ax_lon.legend(frameon=False, fontsize=7, loc="upper right")

    ax_blank = fig.add_subplot(gs[1, 1])
    ax_blank.axis("off")
    ax_blank.text(
        0.0,
        0.75,
        f"Members: {len(members)}\n"
        f"tau = {int(config['tau_max_days'])} days\n"
        f"null p = {config['selected_percentile']}%\n"
        "Undirected Qij links",
        fontsize=10,
        va="top",
    )

    fig.suptitle("Corrected significant Qij network: node mean geographical link distance", fontsize=14)
    out_base = figdir / "ensemble_node_mean_link_distance_3panel"
    fig.savefig(out_base.with_suffix(".png"), dpi=300, bbox_inches="tight")
    fig.savefig(out_base.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)


def make_ensemble_products(members: list[str], config: dict) -> None:
    degree_maps = []
    degree_coslat_maps = []
    link_pdfs = []
    link_stats = []
    node_mean_maps = []
    successful_members = []
    for member in tqdm(members, desc="ensemble products"):
        path = null_network_path(member, config)
        if not path.exists():
            continue
        try:
            deg = member_degree_outputs(member, config)
            degree_maps.append(deg["degree_map"])
            degree_coslat_maps.append(deg["degree_coslat_map"])
            payload = load_null_payload(member, config)
            suffix = percentile_suffix(config["selected_percentile"])
            A = payload[f"A_undirected_Q_p{suffix}"].astype(np.uint8)
            lat = payload["latitude"].astype(np.float32)
            lon = payload["longitude"].astype(np.float32)
            distances, _, _ = link_distances_from_adjacency(A, lat, lon, config)
            edges, centers, widths, pdf = pdf_from_distances(distances, config)
            link_pdfs.append(pdf)
            node_mean_map = grid_from_nodes(node_mean_link_distance(A, lat, lon, config), lat, lon)
            node_mean_maps.append(node_mean_map)
            plot_map(
                node_mean_map,
                f"{member}: mean link distance per node",
                config["paths"]["ensemble"] / "figures" / f"{member}_node_mean_link_distance.png",
                "Greens",
                "km",
            )
            successful_members.append(member)
            row = {"member": member, "edges": int(np.triu(A, 1).sum()), "mean_distance_km": float(np.nanmean(distances)), "median_distance_km": float(np.nanmedian(distances))}
            for fit_min in config["link_pdf_fit_lower_limits_km"]:
                fit = fit_power_law(centers, pdf, fit_min, config["link_pdf_fit_upper_km"])
                for key, value in fit.items():
                    row[f"fit{int(fit_min)}_{key}"] = value
                if fit_min == min(config["link_pdf_fit_lower_limits_km"]):
                    plot_single_member_link_pdf(
                        centers,
                        pdf,
                        fit,
                        config["paths"]["ensemble"] / "figures" / f"{member}_link_distance_pdf",
                        f"{member}: Link-Distance PDF",
                        config,
                    )
            link_stats.append(row)
        except Exception as exc:
            print(f"[ensemble] skipping {member}: {exc!r}")
    if not successful_members:
        print("[ensemble] No completed members available.")
        return
    degree_stack = xr.concat(degree_maps, dim=pd.Index(successful_members, name="member"))
    degree_coslat_stack = xr.concat(degree_coslat_maps, dim=pd.Index(successful_members, name="member"))
    plot_ensemble_degree_maps(degree_stack, degree_coslat_stack, config)
    pdf_matrix = np.vstack(link_pdfs)
    mean_pdf = np.nanmean(pdf_matrix, axis=0)
    p05_pdf = np.nanpercentile(pdf_matrix, 5, axis=0)
    p95_pdf = np.nanpercentile(pdf_matrix, 95, axis=0)
    fit = fit_power_law(centers, mean_pdf, min(config["link_pdf_fit_lower_limits_km"]), config["link_pdf_fit_upper_km"])
    plot_link_pdf(centers, mean_pdf, p05_pdf, p95_pdf, fit, config["paths"]["ensemble"] / "figures" / "ensemble_link_distance_pdf", "Ensemble Link-Distance PDF", config)
    pd.DataFrame(link_stats).to_csv(config["paths"]["ensemble"] / "metrics" / "ensemble_link_distance_member_stats.csv", index=False)
    pd.DataFrame({"bin_center_km": centers, "mean_pdf": mean_pdf, "p05_pdf": p05_pdf, "p95_pdf": p95_pdf}).to_csv(config["paths"]["ensemble"] / "metrics" / "ensemble_link_distance_pdf.csv", index=False)
    plot_node_mean_distance_3panel(node_mean_maps, successful_members, config)


def run_stage(stage_name: str, members: list[str], func, config: dict, *args) -> list[dict]:
    print(f"\n=== {stage_name} ===")
    records = []
    for member in tqdm(members, desc=stage_name):
        record = func(member, config, *args) if args else func(member, config)
        records.append(record)
        print(record)
    write_log(stage_name, records, config)
    return records


def main() -> None:
    args = parse_args()
    config = apply_cli_overrides(CONFIG, args)
    set_num_threads(int(config["n_numba_threads"]))
    config_path = config["paths"]["ensemble"] / "metrics" / "combined_pipeline_config.json"
    serializable = {k: (str(v) if isinstance(v, Path) else v) for k, v in config.items() if k != "paths"}
    serializable["paths"] = {k: str(v) for k, v in config["paths"].items()}
    config_path.write_text(json.dumps(serializable, indent=2))
    print(f"Members: {config['members']}")
    print(f"Config saved: {config_path}")
    target_grid = make_target_grid(config)
    run_stage("regrid", config["members"], stage_regrid_member, config, target_grid)
    run_stage("event_series", config["members"], stage_event_series_member, config)
    run_stage("corrected_es", config["members"], stage_es_member, config)
    print("\n=== shared null lookup ===")
    shared_lookup = build_or_load_shared_null_lookup(config["members"], config)
    shared_lookup_path_value = shared_null_lookup_path(
        float(config["tau_max_days"]),
        int(shared_lookup["n_time"].iloc[0]),
        int(config["minimum_events_per_node"]),
        int(max(shared_lookup["li"].max(), shared_lookup["lj"].max())),
        config,
    )
    compare_shared_lookup_to_member_specific(config["members"], shared_lookup, config)
    run_stage("null_network", config["members"], stage_null_network_member, config, shared_lookup, shared_lookup_path_value)
    print("\n=== ensemble/per-member plots ===")
    make_ensemble_products(config["members"], config)
    print("Pipeline complete.")


if __name__ == "__main__":
    main()
