#!/usr/bin/env python
from __future__ import annotations

import json
import math
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from numba import njit, prange, set_num_threads
from tqdm.auto import tqdm


CONFIG = {
    "members": [f"member_{i:03d}" for i in range(1, 11)],
    "tau_values": np.array([3, 5, 8, 10, 15], dtype=np.float32),
    "minimum_events_per_node": 3,
    "event_count_buffer": 20,
    "null_percentiles": [99.0, 99.5],
    "n_surrogates": 500,
    "n_jobs": 32,
    "numba_threads": 32,
    "random_seed": 42,
    "overwrite_es": False,
    "overwrite_null_lookup": False,
    "overwrite_networks": False,
    "event_dir": Path("/mnt/nas/home_aman/era5_daily_1p5/CESM_LENS_JJA_PRECT_3deg_event_series"),
    "old_tau10_dir": Path("/mnt/nas/home_aman/era5_daily_1p5/CESM_LENS_3deg_corrected_ES_Cij_Qij_qij"),
    "es_output_dir": Path("/mnt/nas/home_aman/era5_daily_1p5/CESM_LENS_3deg_multi_tau_corrected_ES_Cij_Qij_qij"),
    "network_output_dir": Path("/mnt/nas/home_aman/era5_daily_1p5/CESM_LENS_3deg_multi_tau_pairwise_null_networks_shared10"),
    "network_file_suffix": "shared10",
}

CONFIG["es_output_dir"].mkdir(parents=True, exist_ok=True)
CONFIG["network_output_dir"].mkdir(parents=True, exist_ok=True)
try:
    set_num_threads(int(CONFIG["numba_threads"]))
except ValueError:
    # Joblib worker processes can inherit a very small CPU affinity mask.  Keep
    # imports safe there; the parent script may still configure more threads.
    set_num_threads(max(1, min(2, os.cpu_count() or 1)))


def event_file(member: str) -> Path:
    return CONFIG["event_dir"] / f"{member}_p95_wetday_event_series_3deg_JJA.npz"


def es_file(member: str) -> Path:
    return CONFIG["es_output_dir"] / f"{member}_tau03_05_08_10_15_corrected_Cij_Cji_Qij_qij_ESij.npz"


def old_tau10_file(member: str) -> Path:
    return CONFIG["old_tau10_dir"] / f"{member}_tau10_corrected_Cij_Cji_Qij_qij_ESij.npz"


def network_file(member: str) -> Path:
    return CONFIG["network_output_dir"] / f"{member}_tau03_05_08_10_15_pairwise_null_networks_{CONFIG['network_file_suffix']}.npz"


NULL_LOOKUP_FILE = CONFIG["network_output_dir"] / "shared10_tau03_05_08_10_15_pairwise_null_lookup_500surrogates.csv"
RUN_LOG_FILE = CONFIG["network_output_dir"] / "multi_tau_10member_processing_log.csv"


def percentile_suffix(value: float) -> str:
    return str(float(value)).replace(".", "p")


def load_event_payload(member: str) -> dict:
    payload = np.load(event_file(member), allow_pickle=True)
    event_count_all = payload["event_count"].astype(np.int32)
    valid_node_mask = event_count_all >= int(CONFIG["minimum_events_per_node"])
    return {
        "event_times": np.ascontiguousarray(payload["event_times"].astype(np.float32)[valid_node_mask]),
        "event_count": np.ascontiguousarray(event_count_all[valid_node_mask]),
        "node_id": payload["node_id"].astype(np.int32)[valid_node_mask],
        "latitude": payload["latitude"].astype(np.float32)[valid_node_mask],
        "longitude": payload["longitude"].astype(np.float32)[valid_node_mask],
        "valid_node_mask": valid_node_mask.astype(bool),
        "time_values": payload["time_values"],
    }


@njit(nogil=True)
def local_half_gap(times, count, idx):
    min_gap = 1.0e20
    if idx > 0:
        gap = times[idx] - times[idx - 1]
        if gap < min_gap:
            min_gap = gap
    if idx < count - 1:
        gap = times[idx + 1] - times[idx]
        if gap < min_gap:
            min_gap = gap
    if min_gap == 1.0e20:
        return 0.0
    return 0.5 * min_gap


@njit(nogil=True)
def count_pair_all_tau(times_i, count_i, times_j, count_j, tau_values):
    n_tau = tau_values.size
    cij = np.zeros(n_tau, dtype=np.float32)
    cji = np.zeros(n_tau, dtype=np.float32)
    max_tau = tau_values[n_tau - 1]
    for ii in range(count_i):
        ti = times_i[ii]
        tau_i = local_half_gap(times_i, count_i, ii)
        for jj in range(count_j):
            tj = times_j[jj]
            dt_signed = tj - ti
            if dt_signed == 0.0:
                for k in range(n_tau):
                    cij[k] += 0.5
                    cji[k] += 0.5
            else:
                dt = abs(dt_signed)
                if dt > max_tau:
                    continue
                tau_j = local_half_gap(times_j, count_j, jj)
                half_gap = tau_i if tau_i < tau_j else tau_j
                if dt <= half_gap:
                    if dt_signed > 0.0:
                        for k in range(n_tau):
                            if dt <= tau_values[k]:
                                cji[k] += 1.0
                    else:
                        for k in range(n_tau):
                            if dt <= tau_values[k]:
                                cij[k] += 1.0
    return cij, cji


@njit(parallel=True, nogil=True)
def corrected_multi_tau_matrices(event_times, event_count, tau_values):
    n_tau = tau_values.size
    n_nodes = event_times.shape[0]
    Cij = np.zeros((n_tau, n_nodes, n_nodes), dtype=np.float32)
    Cji = np.zeros((n_tau, n_nodes, n_nodes), dtype=np.float32)
    ESij = np.zeros((n_tau, n_nodes, n_nodes), dtype=np.float32)
    ESji = np.zeros((n_tau, n_nodes, n_nodes), dtype=np.float32)
    Qij = np.zeros((n_tau, n_nodes, n_nodes), dtype=np.float32)
    qij = np.zeros((n_tau, n_nodes, n_nodes), dtype=np.float32)
    for i in prange(n_nodes - 1):
        ci = event_count[i]
        for j in range(i + 1, n_nodes):
            cj = event_count[j]
            norm = math.sqrt(ci * cj)
            if norm <= 0.0:
                continue
            cij_vec, cji_vec = count_pair_all_tau(event_times[i], ci, event_times[j], cj, tau_values)
            for k in range(n_tau):
                cij = cij_vec[k]
                cji = cji_vec[k]
                esij = cij / norm
                esji = cji / norm
                q_abs = esij + esji
                q_signed = esij - esji
                Cij[k, i, j] = cij
                Cji[k, i, j] = cji
                ESij[k, i, j] = esij
                ESji[k, i, j] = esji
                Qij[k, i, j] = q_abs
                qij[k, i, j] = q_signed
                Cij[k, j, i] = cji
                Cji[k, j, i] = cij
                ESij[k, j, i] = esji
                ESji[k, j, i] = esij
                Qij[k, j, i] = q_abs
                qij[k, j, i] = -q_signed
    return Cij, Cji, ESij, ESji, Qij, qij


@njit(nogil=True)
def surrogate_pair_all_tau(times_i, count_i, times_j, count_j, tau_values):
    cij, cji = count_pair_all_tau(times_i, count_i, times_j, count_j, tau_values)
    n_tau = tau_values.size
    esij = np.zeros(n_tau, dtype=np.float32)
    esji = np.zeros(n_tau, dtype=np.float32)
    q = np.zeros(n_tau, dtype=np.float32)
    absq = np.zeros(n_tau, dtype=np.float32)
    norm = math.sqrt(count_i * count_j)
    for k in range(n_tau):
        esij[k] = cij[k] / norm
        esji[k] = cji[k] / norm
        q[k] = esij[k] + esji[k]
        absq[k] = abs(esij[k] - esji[k])
    return esij, esji, q, absq


@njit(parallel=True, nogil=True)
def apply_thresholds_all_tau(Qij, ESij, qij, event_count, Qcrit, EScrit, absqcrit):
    n_tau, n, _ = Qij.shape
    A_Q = np.zeros((n_tau, n, n), dtype=np.uint8)
    A_ES = np.zeros((n_tau, n, n), dtype=np.uint8)
    A_qsigned = np.zeros((n_tau, n, n), dtype=np.int8)
    for k in prange(n_tau):
        for i in range(n):
            li = event_count[i]
            for j in range(n):
                if i == j:
                    continue
                lj = event_count[j]
                if Qij[k, i, j] > Qcrit[k, li, lj]:
                    A_Q[k, i, j] = 1
                if ESij[k, i, j] > EScrit[k, li, lj]:
                    A_ES[k, i, j] = 1
                if abs(qij[k, i, j]) > absqcrit[k, li, lj]:
                    if qij[k, i, j] > 0:
                        A_qsigned[k, i, j] = 1
                    elif qij[k, i, j] < 0:
                        A_qsigned[k, i, j] = -1
    return A_Q, A_ES, A_qsigned


def compute_member_es(member: str) -> dict:
    started = time.time()
    out = es_file(member)
    if out.exists() and not CONFIG["overwrite_es"]:
        z = np.load(out, allow_pickle=True)
        return {"stage": "es", "member": member, "status": "skipped_exists", "output_file": str(out), "nodes": int(z["event_count"].size), "calc_seconds": float(z["calc_seconds"]) if "calc_seconds" in z.files else np.nan, "seconds": round(time.time() - started, 2), "error": ""}
    try:
        payload = load_event_payload(member)
        event_times = payload["event_times"]
        event_count = payload["event_count"]
        tau_values = CONFIG["tau_values"]
        _ = corrected_multi_tau_matrices(event_times[:4], event_count[:4], tau_values)
        calc_start = time.time()
        Cij, Cji, ESij, ESji, Qij, qij = corrected_multi_tau_matrices(event_times, event_count, tau_values)
        calc_seconds = time.time() - calc_start
        for arr in (Cij, Cji, ESij, ESji, Qij, qij):
            for k in range(arr.shape[0]):
                np.fill_diagonal(arr[k], 0.0)
        if np.nanmax(np.abs(Qij - np.swapaxes(Qij, 1, 2))) > 1e-6:
            raise ValueError("Qij symmetry failed")
        if np.nanmax(np.abs(qij + np.swapaxes(qij, 1, 2))) > 1e-6:
            raise ValueError("qij antisymmetry failed")
        np.savez(
            out,
            Cij=Cij,
            Cji=Cji,
            ESij=ESij,
            ESji=ESji,
            Qij=Qij,
            qij=qij,
            tau_values=tau_values,
            event_count=event_count,
            node_id=payload["node_id"],
            latitude=payload["latitude"],
            longitude=payload["longitude"],
            valid_node_mask=payload["valid_node_mask"],
            time_values=payload["time_values"],
            member_id=np.array(member),
            minimum_events_per_node=np.array(CONFIG["minimum_events_per_node"], dtype=np.int32),
            corrected_condition=np.array("0 < dt <= min(local_half_gap, tau_max); simultaneous events receive 0.5"),
            formula_Qij=np.array("(Cij + Cji) / sqrt(Si * Sj)"),
            formula_qij=np.array("(Cij - Cji) / sqrt(Si * Sj)"),
            calc_seconds=np.array(calc_seconds, dtype=np.float32),
        )
        return {"stage": "es", "member": member, "status": "done", "output_file": str(out), "nodes": int(event_count.size), "calc_seconds": round(calc_seconds, 2), "seconds": round(time.time() - started, 2), "error": ""}
    except Exception as exc:
        return {"stage": "es", "member": member, "status": "failed", "output_file": str(out), "seconds": round(time.time() - started, 2), "error": repr(exc)}


def validate_tau10(member: str) -> dict:
    started = time.time()
    old_path = old_tau10_file(member)
    if not old_path.exists():
        return {"stage": "validate_tau10", "member": member, "status": "missing_old", "seconds": round(time.time() - started, 2), "error": str(old_path)}
    try:
        new = np.load(es_file(member), allow_pickle=True)
        old = np.load(old_path, allow_pickle=True)
        idx = int(np.where(new["tau_values"] == 10)[0][0])
        new_Q = new["Qij"][idx].astype(np.float32)
        old_Q = old["Qij"].astype(np.float32)
        upper = np.triu_indices(new_Q.shape[0], 1)
        diff = new_Q[upper] - old_Q[upper]
        max_abs = float(np.max(np.abs(diff)))
        mean_abs = float(np.mean(np.abs(diff)))
        corr = float(np.corrcoef(new_Q[upper], old_Q[upper])[0, 1])
        status = "done" if max_abs < 1e-6 else "failed"
        return {"stage": "validate_tau10", "member": member, "status": status, "max_abs_difference": max_abs, "mean_abs_difference": mean_abs, "pearson": corr, "seconds": round(time.time() - started, 2), "error": ""}
    except Exception as exc:
        return {"stage": "validate_tau10", "member": member, "status": "failed", "seconds": round(time.time() - started, 2), "error": repr(exc)}


def event_count_inventory() -> dict:
    time_ref = None
    all_counts = []
    rows = []
    for member in CONFIG["members"]:
        payload = load_event_payload(member)
        counts = payload["event_count"]
        times = payload["time_values"]
        if time_ref is None:
            time_ref = times
        elif len(times) != len(time_ref) or np.any(times != time_ref):
            raise ValueError(f"time axis mismatch for {member}")
        all_counts.append(counts)
        rows.append({"member": member, "nodes": int(counts.size), "min_events": int(counts.min()), "max_events": int(counts.max()), "mean_events": float(counts.mean())})
    all_counts = np.concatenate(all_counts)
    observed_min = int(all_counts.min())
    observed_max = int(all_counts.max())
    buffered_max = min(int(len(time_ref)), observed_max + int(CONFIG["event_count_buffer"]))
    inv = pd.DataFrame(rows)
    inv.to_csv(CONFIG["network_output_dir"] / "shared10_event_count_inventory.csv", index=False)
    return {"n_time": int(len(time_ref)), "min_events": observed_min, "observed_max": observed_max, "buffered_max": buffered_max}


def full_count_pairs(min_events: int, max_events: int) -> list[tuple[int, int]]:
    return [(m, n) for m in range(min_events, max_events + 1) for n in range(m, max_events + 1)]


def compute_null_row(m, n, n_time, seed):
    rng = np.random.default_rng(int(seed))
    n_tau = len(CONFIG["tau_values"])
    n_sur = int(CONFIG["n_surrogates"])
    esij_values = np.empty((n_sur, n_tau), dtype=np.float32)
    esji_values = np.empty((n_sur, n_tau), dtype=np.float32)
    q_values = np.empty((n_sur, n_tau), dtype=np.float32)
    absq_values = np.empty((n_sur, n_tau), dtype=np.float32)
    for r in range(n_sur):
        ti = np.sort(rng.choice(n_time, size=int(m), replace=False)).astype(np.float32)
        tj = np.sort(rng.choice(n_time, size=int(n), replace=False)).astype(np.float32)
        esij, esji, q, absq = surrogate_pair_all_tau(ti, int(m), tj, int(n), CONFIG["tau_values"])
        esij_values[r] = esij
        esji_values[r] = esji
        q_values[r] = q
        absq_values[r] = absq
    rows = []
    for k, tau in enumerate(CONFIG["tau_values"]):
        row = {"tau": float(tau), "M": int(m), "N": int(n), "n_time": int(n_time), "n_surrogates": n_sur, "mean_Qij": float(q_values[:, k].mean()), "std_Qij": float(q_values[:, k].std())}
        for p in CONFIG["null_percentiles"]:
            suffix = percentile_suffix(p)
            row[f"ESij_p{suffix}"] = float(np.percentile(esij_values[:, k], p))
            row[f"ESji_p{suffix}"] = float(np.percentile(esji_values[:, k], p))
            row[f"Qij_p{suffix}"] = float(np.percentile(q_values[:, k], p))
            row[f"abs_qij_p{suffix}"] = float(np.percentile(absq_values[:, k], p))
        rows.append(row)
    return rows


def build_shared_null_lookup() -> pd.DataFrame:
    info = event_count_inventory()
    pairs = full_count_pairs(info["min_events"], info["buffered_max"])
    existing = pd.read_csv(NULL_LOOKUP_FILE) if NULL_LOOKUP_FILE.exists() and not CONFIG["overwrite_null_lookup"] else pd.DataFrame()
    done = set()
    if not existing.empty:
        done = set(map(tuple, existing[["M", "N"]].drop_duplicates().to_numpy(dtype=int)))
    todo = [(m, n) for (m, n) in pairs if (m, n) not in done]
    print(f"[null] n_time={info['n_time']} observed_range={info['min_events']}..{info['observed_max']} buffered_max={info['buffered_max']}")
    print(f"[null] required_pairs={len(pairs)} done={len(done)} remaining={len(todo)}")
    _ = surrogate_pair_all_tau(np.array([1, 5, 9], dtype=np.float32), 3, np.array([2, 6, 10], dtype=np.float32), 3, CONFIG["tau_values"])
    lookup_df = existing.copy() if not existing.empty else pd.DataFrame()
    if todo:
        def task(idx_pair):
            idx, (m, n) = idx_pair
            seed = int(CONFIG["random_seed"] + idx * 1009 + m * 37 + n * 101)
            return compute_null_row(m, n, info["n_time"], seed)
        batch_size = 64
        with Parallel(n_jobs=int(CONFIG["n_jobs"]), backend="loky", batch_size=1) as parallel:
            for start in tqdm(range(0, len(todo), batch_size), desc="shared null batches"):
                batch = todo[start:start + batch_size]
                nested = parallel(delayed(task)(item) for item in enumerate(batch, start + len(done)))
                rows = [row for rr in nested for row in rr]
                new_df = pd.DataFrame(rows)
                lookup_df = pd.concat([lookup_df, new_df], ignore_index=True) if not lookup_df.empty else new_df
                lookup_df = lookup_df.drop_duplicates(["tau", "M", "N"], keep="last").sort_values(["tau", "M", "N"])
                lookup_df.to_csv(NULL_LOOKUP_FILE, index=False)
                print(f"[null] checkpoint rows={len(lookup_df)} pairs={lookup_df[['M','N']].drop_duplicates().shape[0]}")
    metadata = {
        "members": CONFIG["members"],
        "tau_values": CONFIG["tau_values"].tolist(),
        "n_time": info["n_time"],
        "observed_max_events": info["observed_max"],
        "buffered_max_events": info["buffered_max"],
        "n_surrogates": CONFIG["n_surrogates"],
        "lookup_file": str(NULL_LOOKUP_FILE),
    }
    NULL_LOOKUP_FILE.with_suffix(".json").write_text(json.dumps(metadata, indent=2))
    return lookup_df


def threshold_grids(lookup: pd.DataFrame, col: str, max_count: int) -> np.ndarray:
    grids = []
    for tau in CONFIG["tau_values"]:
        sub = lookup[np.isclose(lookup["tau"], float(tau))]
        grid = np.full((max_count + 1, max_count + 1), np.nan, dtype=np.float32)
        for row in sub.itertuples(index=False):
            m = int(row.M)
            n = int(row.N)
            if m <= max_count and n <= max_count:
                val = np.float32(getattr(row, col))
                grid[m, n] = val
                grid[n, m] = val
        grids.append(grid)
    return np.asarray(grids, dtype=np.float32)


def ordered_es_grids(lookup: pd.DataFrame, suffix: str, max_count: int) -> np.ndarray:
    grids = []
    for tau in CONFIG["tau_values"]:
        sub = lookup[np.isclose(lookup["tau"], float(tau))]
        grid = np.full((max_count + 1, max_count + 1), np.nan, dtype=np.float32)
        for row in sub.itertuples(index=False):
            m = int(row.M)
            n = int(row.N)
            if m <= max_count and n <= max_count:
                grid[m, n] = np.float32(getattr(row, f"ESij_p{suffix}"))
                grid[n, m] = np.float32(getattr(row, f"ESji_p{suffix}"))
        grids.append(grid)
    return np.asarray(grids, dtype=np.float32)


def build_member_networks(member: str, lookup: pd.DataFrame) -> dict:
    started = time.time()
    out = network_file(member)
    if out.exists() and not CONFIG["overwrite_networks"]:
        return {"stage": "network", "member": member, "status": "skipped_exists", "output_file": str(out), "seconds": round(time.time() - started, 2), "error": ""}
    try:
        obs = np.load(es_file(member), allow_pickle=True)
        event_count = obs["event_count"].astype(np.int32)
        max_count = int(event_count.max())
        arrays = {}
        rows = []
        for p in CONFIG["null_percentiles"]:
            suffix = percentile_suffix(p)
            Qcrit = threshold_grids(lookup, f"Qij_p{suffix}", max_count)
            EScrit = ordered_es_grids(lookup, suffix, max_count)
            absqcrit = threshold_grids(lookup, f"abs_qij_p{suffix}", max_count)
            A_Q, A_ES, A_qsigned = apply_thresholds_all_tau(obs["Qij"].astype(np.float32), obs["ESij"].astype(np.float32), obs["qij"].astype(np.float32), event_count, Qcrit, EScrit, absqcrit)
            for k, tau in enumerate(CONFIG["tau_values"]):
                np.fill_diagonal(A_Q[k], 0)
                np.fill_diagonal(A_ES[k], 0)
                np.fill_diagonal(A_qsigned[k], 0)
                if np.max(np.abs(A_Q[k].astype(np.int16) - A_Q[k].T.astype(np.int16))) != 0:
                    raise ValueError("A_Q symmetry failed")
                possible = A_Q.shape[1] * (A_Q.shape[1] - 1) // 2
                rows.append({"member": member, "tau": float(tau), "percentile": float(p), "undirected_Q_edges": int(np.triu(A_Q[k], 1).sum()), "undirected_Q_density": float(np.triu(A_Q[k], 1).sum() / possible), "directed_ES_edges": int(A_ES[k].sum()), "signed_q_nonzero_edges": int(np.count_nonzero(A_qsigned[k]))})
            arrays[f"A_undirected_Q_p{suffix}"] = A_Q
            arrays[f"A_directed_ES_p{suffix}"] = A_ES
            arrays[f"A_signed_q_p{suffix}"] = A_qsigned
        np.savez(
            out,
            **arrays,
            tau_values=CONFIG["tau_values"],
            event_count=event_count,
            node_id=obs["node_id"].astype(np.int32),
            latitude=obs["latitude"].astype(np.float32),
            longitude=obs["longitude"].astype(np.float32),
            member_id=np.array(member),
            null_percentiles=np.asarray(CONFIG["null_percentiles"], dtype=np.float32),
            n_surrogates=np.array(CONFIG["n_surrogates"], dtype=np.int32),
            null_lookup_file=np.array(str(NULL_LOOKUP_FILE)),
            network_definitions=np.array("A_Q uses Qij; A_ES uses directional ESij; A_signed_q uses sign(qij) where abs(qij) exceeds null threshold."),
        )
        pd.DataFrame(rows).to_csv(CONFIG["network_output_dir"] / f"{member}_tau03_05_08_10_15_network_summary.csv", index=False)
        return {"stage": "network", "member": member, "status": "done", "output_file": str(out), "seconds": round(time.time() - started, 2), "error": ""}
    except Exception as exc:
        return {"stage": "network", "member": member, "status": "failed", "output_file": str(out), "seconds": round(time.time() - started, 2), "error": repr(exc)}


def append_log(rows: list[dict]):
    df = pd.DataFrame(rows)
    if RUN_LOG_FILE.exists():
        old = pd.read_csv(RUN_LOG_FILE)
        df = pd.concat([old, df], ignore_index=True)
    df.to_csv(RUN_LOG_FILE, index=False)
    print(f"[log] {RUN_LOG_FILE}")


def main():
    total_start = time.time()
    logs = []
    print("Members:", CONFIG["members"])
    print("Output ES:", CONFIG["es_output_dir"])
    print("Output networks:", CONFIG["network_output_dir"])
    for member in tqdm(CONFIG["members"], desc="multi-tau ES"):
        result = compute_member_es(member)
        print(result)
        logs.append(result)
        val = validate_tau10(member)
        print(val)
        logs.append(val)
        append_log([result, val])
    lookup = build_shared_null_lookup()
    for member in tqdm(CONFIG["members"], desc="multi-tau networks"):
        result = build_member_networks(member, lookup)
        print(result)
        logs.append(result)
        append_log([result])
    total_seconds = time.time() - total_start
    summary = {
        "members": CONFIG["members"],
        "tau_values": CONFIG["tau_values"].tolist(),
        "total_seconds": total_seconds,
        "total_minutes": total_seconds / 60.0,
        "run_log": str(RUN_LOG_FILE),
        "null_lookup": str(NULL_LOOKUP_FILE),
    }
    (CONFIG["network_output_dir"] / "multi_tau_10member_run_summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
