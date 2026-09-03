#!/usr/bin/env python
from __future__ import annotations

import json
import time
from pathlib import Path

import pandas as pd
from tqdm.auto import tqdm

import run_cesm_lens_3deg_pipeline as base
import run_multi_tau_corrected_es_10members as mt


MEMBERS = [f"member_{i:03d}" for i in range(1, 101)]
NAS_ROOT = Path("/mnt/nas/home_aman/era5_daily_1p5")
OUTPUT_ROOT = NAS_ROOT / "CESM_LENS_3deg_multi_tau_pairwise_null_networks_shared100"
OUTPUT_ROOT.mkdir(parents=True, exist_ok=True)

PREPROCESS_LOG = OUTPUT_ROOT / "preprocess_regrid_event_series_log.csv"
RUN_LOG = OUTPUT_ROOT / "multi_tau_100member_processing_log.csv"
SUMMARY_JSON = OUTPUT_ROOT / "multi_tau_100member_run_summary.json"


def append_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    new = pd.DataFrame(rows)
    if path.exists():
        old = pd.read_csv(path)
        new = pd.concat([old, new], ignore_index=True)
        subset = [c for c in ["stage", "member", "output_file"] if c in new.columns]
        if subset:
            new = new.drop_duplicates(subset, keep="last")
    new.to_csv(path, index=False)


def configure_base() -> dict:
    config = dict(base.CONFIG)
    config["members"] = MEMBERS
    config["overwrite"] = False
    config["make_plots"] = False
    config["n_jobs"] = 32
    config["n_numba_threads"] = 32
    return config


def configure_multi_tau() -> None:
    mt.CONFIG["members"] = MEMBERS
    mt.CONFIG["network_output_dir"] = OUTPUT_ROOT
    mt.CONFIG["overwrite_es"] = False
    mt.CONFIG["overwrite_null_lookup"] = False
    mt.CONFIG["overwrite_networks"] = False
    mt.CONFIG["n_jobs"] = 32
    mt.CONFIG["numba_threads"] = 32
    mt.CONFIG["event_count_buffer"] = 20
    mt.CONFIG["network_file_suffix"] = "shared100"
    mt.CONFIG["network_output_dir"].mkdir(parents=True, exist_ok=True)
    mt.NULL_LOOKUP_FILE = OUTPUT_ROOT / "shared100_tau03_05_08_10_15_pairwise_null_lookup_500surrogates.csv"
    mt.RUN_LOG_FILE = RUN_LOG


def existing_counts() -> dict:
    return {
        "regrid_files": len(list((NAS_ROOT / "CESM_LENS_JJA_PRECT_3deg").glob("member_*_PRECT_JJA_1980_2014_3deg_bilinear.nc"))),
        "event_npz_files": len(list((NAS_ROOT / "CESM_LENS_JJA_PRECT_3deg_event_series").glob("member_*_p95_wetday_event_series_3deg_JJA.npz"))),
        "multi_tau_es_files": len(list((NAS_ROOT / "CESM_LENS_3deg_multi_tau_corrected_ES_Cij_Qij_qij").glob("member_*_tau03_05_08_10_15_corrected_Cij_Cji_Qij_qij_ESij.npz"))),
        "multi_tau_network_files": len(list(OUTPUT_ROOT.glob("member_*_tau03_05_08_10_15_pairwise_null_networks_shared100.npz"))),
    }


def main() -> None:
    started = time.time()
    print("Starting 100-member multi-tau corrected ES orchestrator")
    print("Members:", MEMBERS[0], "to", MEMBERS[-1])
    print("Output root:", OUTPUT_ROOT)
    print("Initial counts:", existing_counts())

    base_config = configure_base()
    target_grid = base.make_target_grid(base_config)
    preprocess_rows = []
    for member in tqdm(MEMBERS, desc="regrid missing members"):
        t0 = time.time()
        try:
            result = base.stage_regrid_member(member, base_config, target_grid)
        except Exception as exc:
            result = {"stage": "regrid", "member": member, "status": "failed", "output_file": str(base.regrid_output_path(member, base_config)), "seconds": round(time.time() - t0, 2), "error": repr(exc)}
        print(result, flush=True)
        preprocess_rows.append(result)
        append_csv(PREPROCESS_LOG, [result])

    for member in tqdm(MEMBERS, desc="event-series missing members"):
        t0 = time.time()
        try:
            result = base.stage_event_series_member(member, base_config)
        except Exception as exc:
            result = {"stage": "event_series", "member": member, "status": "failed", "output_file": str(base.event_npz_path(member, base_config)), "seconds": round(time.time() - t0, 2), "error": repr(exc)}
        print(result, flush=True)
        preprocess_rows.append(result)
        append_csv(PREPROCESS_LOG, [result])

    configure_multi_tau()
    run_rows = []
    for member in tqdm(MEMBERS, desc="multi-tau ES"):
        result = mt.compute_member_es(member)
        print(result, flush=True)
        run_rows.append(result)
        append_csv(RUN_LOG, [result])
        val = mt.validate_tau10(member)
        print(val, flush=True)
        run_rows.append(val)
        append_csv(RUN_LOG, [val])

    lookup = mt.build_shared_null_lookup()
    for member in tqdm(MEMBERS, desc="multi-tau networks"):
        result = mt.build_member_networks(member, lookup)
        print(result, flush=True)
        run_rows.append(result)
        append_csv(RUN_LOG, [result])

    total_seconds = time.time() - started
    summary = {
        "members": MEMBERS,
        "total_seconds": total_seconds,
        "total_minutes": total_seconds / 60,
        "counts": existing_counts(),
        "preprocess_log": str(PREPROCESS_LOG),
        "run_log": str(RUN_LOG),
        "null_lookup": str(mt.NULL_LOOKUP_FILE),
        "output_root": str(OUTPUT_ROOT),
    }
    SUMMARY_JSON.write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
