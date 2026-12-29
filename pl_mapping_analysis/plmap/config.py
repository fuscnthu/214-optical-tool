"""Paths, map geometry, detector and noise constants shared by every step.

Paths can be overridden with environment variables:
  PLMAP_MAP   mapping file (one spectrum per line, comma separated)   default data/mapping.txt
  PLMAP_WL    wavelength file (one value in nm per line)               default data/50g_650nm.txt
  PLMAP_OUT   output folder                                            default outputs/
  PLMAP_NX, PLMAP_NY  map size (points per row, rows)                  default 21, 31
"""
import os
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
MAP_FILE = Path(os.environ.get("PLMAP_MAP", DATA_DIR / "mapping.txt"))
WL_FILE = Path(os.environ.get("PLMAP_WL", DATA_DIR / "50g_650nm.txt"))
OUT_DIR = Path(os.environ.get("PLMAP_OUT", ROOT / "outputs"))
FIG_DIR = OUT_DIR / "figures"
TAB_DIR = OUT_DIR / "tables"
CACHE_DIR = OUT_DIR / "cache"

# Map geometry. The file is row-major: NX points per row, NY rows. The measurement was a
# serpentine scan, but the acquisition software already wrote it back in row order
# (reversing odd rows drops the row-to-row correlation from 0.97 to -0.3).
NX = int(os.environ.get("PLMAP_NX", 21))
NY = int(os.environ.get("PLMAP_NY", 31))
N = NX * NY

# Detector
SAT_LEVEL = 64000          # counts; peaks clip at ~64 930
READ_VAR = 70.0            # read-noise variance (counts^2), from the signal-free region < 550 nm
GAIN = 1.25                # shot-noise variance per count, from the data

HC = 1239.84               # eV nm


def noise_var(counts):
    """Expected noise variance per channel: read noise + shot noise."""
    return READ_VAR + GAIN * np.clip(counts, 0, None)


def set_grid(nx, ny):
    """Change the map size at run time (used by the band-analysis scripts for other maps)."""
    global NX, NY, N
    NX, NY, N = int(nx), int(ny), int(nx) * int(ny)


def ensure_dirs():
    for d in (FIG_DIR, TAB_DIR, CACHE_DIR):
        d.mkdir(parents=True, exist_ok=True)
