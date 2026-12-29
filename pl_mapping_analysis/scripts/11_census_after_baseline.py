"""Does removing the broad band first change the peak census?

Runs the census detection on the dark-subtracted spectra, after arPLS and after SNIP. The noise is
always taken from the real counts (after subtraction the values are small, and estimating the noise
from them would create many false peaks).

Result on the 21 x 31 (17h09m) map: arPLS changes almost nothing (2819 -> 2798 detections); SNIP
loses 127 detections, nearly all shoulders on the slope of the 641 nm line (the SNIP baseline bends
there too). The second derivative already ignores broad bands, so the census uses the original data.

Needs outputs/cache/clean.npy (scripts/00_clean.py).
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
from scipy.signal import savgol_filter, savgol_coeffs

from plmap import config as C, io, census, baseline

raw, w, clean, sat = io.load_all()
ok = ~sat
r = (w >= 570) & (w <= 1000); x = w[r]
Y = clean[:, r] - baseline.dark_level(clean, w, 545, 560)[:, None]
BA = baseline.arpls(Y); BS = baseline.snip(Y)
h = savgol_coeffs(census.WIN, census.POLY, deriv=2)
vD = np.array([np.convolve(C.noise_var(v), h ** 2, mode="same") for v in Y])


def detect(M):
    z = -savgol_filter(M, census.WIN, census.POLY, deriv=2, axis=1) / np.sqrt(vD)
    s = np.where((x > 600) & (x < 995))[0]; out = []
    for i in np.where(ok)[0]:
        for k in s:
            if z[i, k] > census.ZMIN and z[i, k] >= z[i, k - 1] and z[i, k] >= z[i, k + 1]:
                out.append((i, x[k]))
    return out


res = {n: detect(M) for n, M in [("original", Y), ("arPLS", Y - BA), ("SNIP", Y - BS)]}
print("total detections:", {n: len(v) for n, v in res.items()})
for n, a, b in census.FAMILIES:
    print(f"{n:9s} " + "  ".join(f"{k}: {len({i for i, p in v if a <= p < b}):4d}" for k, v in res.items()))
o = {(i, round(p, 1)) for i, p in res["original"]}; s = {(i, round(p, 1)) for i, p in res["SNIP"]}
print(f"only in original: {len(o - s)}, only after SNIP: {len(s - o)}")
