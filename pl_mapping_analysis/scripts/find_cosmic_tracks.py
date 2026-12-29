"""List candidate wide cosmic-ray tracks for review.

A candidate sits > 10 sigma above the median spectrum of its 4 neighbours and has a one-channel
jump > 8 sigma that the neighbours do not have. Strong real lines that are only bright in one point
also pass this test, so look at each candidate (--show prints the counts) before patching:
  * cosmic ray: jagged profile (up-down-up), straight ramps left by remove_spikes, or outside the
    emission range;
  * real line: smooth profile over several channels.
Pass the confirmed indices to scripts/band_analysis.py with --patch.

  python scripts/find_cosmic_tracks.py --map data/map.txt --wl data/50g_600nm.txt --nx 21 --ny 31 --show 343,9
"""
import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plmap import config as C  # noqa: E402

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("--map", required=True); p.add_argument("--wl", required=True)
p.add_argument("--nx", type=int, required=True); p.add_argument("--ny", type=int, required=True)
p.add_argument("--show", default="", help="indices whose counts to print next to the neighbour reference")
a = p.parse_args()
C.set_grid(a.nx, a.ny)
from plmap import cleaning  # noqa: E402

w = np.loadtxt(a.wl); d = np.loadtxt(a.map, delimiter=",")
X, _ = cleaning.remove_spikes(d)
cand = cleaning.find_wide_tracks(X, w)
print(f"{len(cand)} candidates (index, row, col, range nm, channels, max z):")
for i, r, c, l1, l2, n, z in cand:
    print(f"  {i:4d}  r{r:<3d} c{c:<3d} {l1:7.1f}-{l2:7.1f} nm  {n:3d} ch  z {z:6.0f}")
for s in [int(v) for v in a.show.split(",") if v.strip()]:
    ref = cleaning.neighbour_reference(X, s, w)
    bad = [c for c in cand if c[0] == s]
    if not bad:
        print(f"index {s}: not a candidate"); continue
    m = (w >= bad[0][3] - 1.5) & (w <= bad[0][4] + 1.5)
    print(f"\nindex {s}:")
    print("  nm       " + " ".join(f"{v:7.1f}" for v in w[m]))
    print("  spectrum " + " ".join(f"{v:7.0f}" for v in X[s, m]))
    print("  neighbour" + " ".join(f"{v:7.0f}" for v in ref[m]))
