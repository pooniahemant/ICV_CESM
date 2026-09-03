from __future__ import annotations

from pathlib import Path

import nbformat as nbf


WORK = Path("/home/mircore/Desktop/era5_daily_1p5/ICV_1_Sep/Directed_divergence_final")
NOTEBOOK = WORK / "01_directed_divergence_final.ipynb"


def md(text: str):
    return nbf.v4.new_markdown_cell(text.strip() + "\n")


def code(text: str):
    return nbf.v4.new_code_cell(text.strip() + "\n")


nb = nbf.v4.new_notebook()
nb["metadata"] = {
    "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
    "language_info": {"name": "python", "pygments_lexer": "ipython3"},
}

nb.cells = [
    md(
        """
# Final Directed Network Divergence Figure

This notebook builds the final CESM2-LENS directed network divergence figure for land and ocean domain-specific networks, with ERA5 and tau sensitivity products in supplementary outputs.

The notebook follows the read-only methodological template `03_landmasked_directed_network_divergence_pathways_executed.ipynb` and does not recompute precipitation extremes, Event Synchronization, q/Q matrices, surrogate/null models, or significant directed adjacency products.
        """
    ),
    code(
        """
CONFIG = {
    # ensemble
    "expected_members": 100,

    # directed ES windows
    "taus": [3, 5, 8, 10, 15],
    "main_tau": 3,

    # preserve old directed-network spatial scale
    "max_distance_km": 2500,

    # divergence
    "use_normalized_divergence": True,
    "minimum_total_degree": 1,

    # high-confidence sign agreement
    "sign_agreement_threshold": 0.80,

    # land handling
    "remove_antarctica": True,

    # maps
    "projection": "Robinson",
    "dpi": 400,
    "save_pdf": True,
    "save_png": True,

    # cache
    "force_rebuild_cache": False,
}
        """
    ),
    md(
        """
## Workflow Guardrails

The workflow starts from final statistically significant directed adjacency matrices and applies only the post-processing required for this figure: short-distance filtering, LAND->LAND and OCEAN->OCEAN edge filtering, degree recomputation, divergence, source/sink sign agreement, leave-one-out diagnostics, EOF diagnostics, ERA5 comparison, and plotting.
        """
    ),
    code(
        """
from pathlib import Path
import json

import pandas as pd
from IPython.display import Image, Markdown, display

WORK = Path("/home/mircore/Desktop/era5_daily_1p5/ICV_1_Sep/Directed_divergence_final")
SCRIPT_DIR = WORK / "scripts"
import sys
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import directed_divergence_final_workflow as workflow

print("Workflow module:", workflow.__file__)
print("Reference notebook:", workflow.REFERENCE_NOTEBOOK)
print("CESM directed networks:", workflow.CESM_NET)
print("ERA5 directed networks:", workflow.ERA5_NET)
        """
    ),
    md(
        """
## Reference-Notebook Method Recovery

The workflow records cells in the read-only reference notebook that contain the q convention, domain filtering, `kout/kin`, relative divergence, and plotting logic.
        """
    ),
    code(
        """
result = workflow.run(CONFIG)
print(json.dumps(result["final_status"], indent=2))
        """
    ),
    code(
        """
display(result["reference_hits"][["cell", "cell_type", "matched_terms"]])
        """
    ),
    md(
        """
## Main Tau3 Results
        """
    ),
    code(
        """
tau = CONFIG["main_tau"]
display(result["tau_summary"][result["tau_summary"]["tau"] == tau])
display(result["era_comparison"][result["era_comparison"]["tau"] == tau])
        """
    ),
    md(
        """
## Final Main Figure 4
        """
    ),
    code(
        """
display(Image(filename=result["final_status"]["main_figure"]))
        """
    ),
    md(
        """
## ERA5 Supplementary Figure
        """
    ),
    code(
        """
display(Image(filename=result["final_status"]["era5_tau3_si"]))
        """
    ),
    md(
        """
## QC And Output Manifest
        """
    ),
    code(
        """
display(result["qc"])
assert result["qc"]["pass"].all(), "Directed divergence final QC failed."

manifest = pd.read_csv(WORK / "tables" / "directed_divergence_final_output_manifest.csv")
display(manifest)
        """
    ),
    md(
        """
## Methodology And Scientific Report
        """
    ),
    code(
        """
display(Markdown((WORK / "methodology.md").read_text()))
display(Markdown((WORK / "report.md").read_text()))
        """
    ),
    code(
        """
print("=" * 60)
print("FINAL DIRECTED DIVERGENCE NOTEBOOK COMPLETE")
print("=" * 60)
print("Main Figure 4:", result["final_status"]["main_figure"])
print("ERA5 SI:", result["final_status"]["era5_tau3_si"])
print("Methodology:", result["final_status"]["methodology"])
print("Report:", result["final_status"]["report"])
print("Paper readiness:", result["final_status"]["paper_readiness"])
print("=" * 60)
        """
    ),
]

nbf.write(nb, NOTEBOOK)
print(NOTEBOOK)
