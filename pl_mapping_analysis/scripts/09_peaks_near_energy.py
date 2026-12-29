"""How many peaks are there at a given energy? (e.g. "2.08 eV" = 596 nm)

Same curvature detection as the census (plmap/census.py), counted at several z thresholds in a
window around the energy and, for comparison, in a control window of the same width with no narrow
lines. If the window has no more detections than the control at low thresholds, what is found
there is noise.

Needs outputs/cache/clean.npy (scripts/00_clean.py).

  python scripts/09_peaks_near_energy.py --energy 2.08 --halfwidth 10 --control 720-740
"""
import argparse
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from plmap import config as C, io, census

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("--energy", type=float, required=True, help="eV")
p.add_argument("--halfwidth", type=float, default=10.0, help="half width of the window in nm")
p.add_argument("--control", default="720-740", help="control window (nm), same width, no narrow lines")
p.add_argument("--thresholds", default="3,3.5,4,5")
a = p.parse_args()

raw, w, clean, sat = io.load_all()
ok = ~sat
lam = C.HC / a.energy
win = (lam - a.halfwidth, lam + a.halfwidth)
ctl = tuple(map(float, a.control.split("-")))
_, Z = census.curvature_z(clean)


def count(lo, hi, th):
    s = np.where((w > lo) & (w < hi))[0]
    hits = []
    for i in np.where(ok)[0]:
        z = Z[i]
        for k in s:
            if z[k] > th and z[k] >= z[k - 1] and z[k] >= z[k + 1]:
                hits.append((i, w[k], z[k]))
    return hits


print(f"{a.energy} eV = {lam:.1f} nm; window {win[0]:.1f}-{win[1]:.1f} nm; control {ctl[0]:g}-{ctl[1]:g} nm; "
      f"{ok.sum()} unsaturated spectra")
print("threshold   window   control")
for th in map(float, a.thresholds.split(",")):
    print(f"  z > {th:<4g}  {len(count(*win, th)):6d}   {len(count(*ctl, th)):6d}")
best = sorted(count(*win, min(map(float, a.thresholds.split(",")))), key=lambda t: -t[2])[:10]
if best:
    print("strongest detections in the window:")
    for i, pos, z in best:
        print(f"  point {int(i)} (r{int(i) // C.NX} c{int(i) % C.NX})  {pos:.2f} nm ({C.HC / pos:.3f} eV)  z = {z:.1f}")
