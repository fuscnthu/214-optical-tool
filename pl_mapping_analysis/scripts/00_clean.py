"""Step 0: remove cosmic rays and cache the cleaned map.

Output: outputs/cache/clean.npy, outputs/cache/spike_mask.npy
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from plmap import config as C, io
from plmap.cleaning import remove_spikes, count_events

if __name__ == "__main__":
    raw = io.load_raw()
    w = io.load_wavelength(raw.shape[1])
    sat = io.saturated(raw)
    clean, mask = remove_spikes(raw)
    np.save(io.cache("clean.npy"), clean)
    np.save(io.cache("spike_mask.npy"), mask)
    print(f"{C.N} spectra x {raw.shape[1]} channels, {w[0]:.1f}-{w[-1]:.1f} nm")
    print(f"saturated spectra (any channel >= {C.SAT_LEVEL}): {sat.sum()}")
    print(f"cosmic rays removed: {count_events(mask)} events, {mask.sum()} channels replaced "
          f"(each event: the spike plus one channel on each side)")
