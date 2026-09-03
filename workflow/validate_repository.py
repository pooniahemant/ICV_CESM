"""Lightweight structural validation; never runs scientific calculations."""

from __future__ import annotations

import csv
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
TAUS = {3, 5, 8, 10, 15}


def require(path: str) -> Path:
    candidate = ROOT / path
    if not candidate.exists():
        raise AssertionError(f"Missing required path: {path}")
    return candidate


def csv_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def validate() -> None:
    required = [
        "README.md",
        "REPRODUCIBILITY.md",
        "DATA_REQUIREMENTS.md",
        "requirements.txt",
        ".gitignore",
        "Degree_analysis/01_degree_analysis.ipynb",
        "Link_length_analysis/01_link_length_analysis.ipynb",
        "CR_ratio_analysis/02_CR_ratio_analysis_publication_layout.ipynb",
        "Directed_divergence_final/01_directed_divergence_final.ipynb",
        "workflow/01_event_series/run_cesm_lens_3deg_pipeline.py",
        "workflow/01_event_series/run_era5_weatherbench2_3deg_network.py",
        "workflow/02_event_synchronization/run_multi_tau_corrected_es_10members.py",
        "workflow/02_event_synchronization/run_multi_tau_corrected_es_100members_orchestrator.py",
        "workflow/03_null_models/05_BUILD_SHARED_500SURR_ES_ADJACENCIES_ONLY.ipynb",
        "workflow/04_network_construction/05_BUILD_SHARED_500SURR_ES_ADJACENCIES_ONLY.ipynb",
        "workflow/05_common_nodes/common_node_index_CESM2_ERA5_with_land_ocean.csv",
        "workflow/provenance/selected_files.csv",
    ]
    for item in required:
        require(item)

    for notebook in ROOT.rglob("*.ipynb"):
        payload = json.loads(notebook.read_text(encoding="utf-8"))
        if not isinstance(payload.get("cells"), list):
            raise AssertionError(f"Invalid notebook structure: {notebook}")

    expected_manifests = {
        "CESM2_UNDIRECTED_ADJACENCY_MANIFEST.csv": 500,
        "CESM2_DIRECTED_ADJACENCY_MANIFEST.csv": 500,
        "ERA5_UNDIRECTED_ADJACENCY_MANIFEST.csv": 5,
        "ERA5_DIRECTED_ADJACENCY_MANIFEST.csv": 5,
    }
    manifest_root = ROOT / "workflow/provenance/manifests"
    for filename, expected_count in expected_manifests.items():
        rows = csv_rows(require(str((manifest_root / filename).relative_to(ROOT))))
        if len(rows) != expected_count:
            raise AssertionError(f"{filename}: expected {expected_count} rows, found {len(rows)}")
        observed_taus = {int(float(row["tau"])) for row in rows}
        if observed_taus != TAUS:
            raise AssertionError(f"{filename}: incorrect tau set {observed_taus}")

    node_expectations = {
        "CESM2_COMMON_NODE_INDEX.csv": 6722,
        "ERA5_COMMON_NODE_INDEX.csv": 6836,
        "common_node_index_CESM2_ERA5.csv": 6638,
        "common_node_index_CESM2_ERA5_with_land_ocean.csv": 6638,
    }
    node_root = ROOT / "workflow/05_common_nodes"
    for filename, expected_count in node_expectations.items():
        rows = csv_rows(require(str((node_root / filename).relative_to(ROOT))))
        if len(rows) != expected_count:
            raise AssertionError(f"{filename}: expected {expected_count} rows, found {len(rows)}")
        matrix_indices = [int(row["matrix_index"]) for row in rows]
        if matrix_indices != list(range(expected_count)):
            raise AssertionError(f"{filename}: matrix index has been reordered")

    provenance = csv_rows(require("workflow/provenance/selected_files.csv"))
    if not provenance or any(row["confidence"] not in {"high", "medium", "low"} for row in provenance):
        raise AssertionError("Invalid selected-files provenance")

    print("Repository structural validation passed.")


if __name__ == "__main__":
    validate()

