"""Path and runtime settings for the archived production workflow.

The authoritative scripts retain their original constants and are intentionally
not rewritten to import this file.  Edit this file and the matching path block
in a production script before running on another system.
"""

from pathlib import Path

PROJECT_ROOT = Path("/home/mircore/Desktop/era5_daily_1p5")
NAS_ROOT = Path("/mnt/nas/home_aman/era5_daily_1p5")

CESM_RAW_ROOT = PROJECT_ROOT / "CESM_LENS/cesm2_lens_daily_prect_1980_2014/raw"
ERA5_RAW_ROOT = PROJECT_ROOT / "ERA5_reanalysis_weatherbench2_JJA_1p5deg/daily_jja_global_1p5"
CESM_INTERMEDIATE_ROOT = NAS_ROOT
ERA5_INTERMEDIATE_ROOT = PROJECT_ROOT / "ICV paper/results/ERA5_weatherbench2_global_3deg"

TAUS = [3, 5, 8, 10, 15]
GRID_RESOLUTION_DEG = 3.0
SEASON = "JJA"
SEASON_MONTHS = [6, 7, 8]
CESM_PERIOD = (1980, 2014)
ERA5_PERIOD = (1981, 2014)

NUMBER_OF_CESM_MEMBERS = 100
NUMBER_OF_WORKERS = 32
NUMBA_THREADS = 32
SURROGATE_COUNT = 500
RANDOM_SEED_BASE = 42

