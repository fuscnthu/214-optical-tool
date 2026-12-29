"""Model-free peak census: every peak and every shoulder hidden inside a larger peak.

1. Curvature: -d2y/dl2 from a Savitzky-Golay filter (9 channels = 4.8 nm, cubic).
   A peak or a shoulder is a local maximum of -d2y/dl2.
2. Noise: read + shot noise propagated through the same filter. On peak-free regions the
   resulting z values have a standard deviation of 1.0-1.1.
3. Detection: local maximum with z > 5. The false-positive rate, measured on 700-950 nm
   where there are no narrow lines, is ~0.2 false peaks in 620-650 nm over the whole map.
4. Position: parabolic interpolation of the curvature maximum.
5. Groups: positions from all spectra pooled; boundaries at the minima of their density
   (humps smaller than 10 detections merged into a neighbour).
"""
import numpy as np
from scipy.signal import savgol_filter, savgol_coeffs, find_peaks

from . import config as C

WIN, POLY, ZMIN = 9, 3, 5.0
DETECT_RANGE = (600.0, 1000.0)

# name, lower bound, upper bound (nm)
FAMILIES = [
    ("625 sat.", 623.3, 628.5),
    ("634.9", 633.0, 636.3),
    ("637.6", 636.3, 639.3),
    ("641.1", 639.3, 642.5),
    ("642.9", 642.5, 643.3),
    ("644.3", 643.3, 645.0),
    ("645.7", 645.0, 646.7),
    ("647.7", 646.7, 648.8),
]
# the same detection extended to the red band (groups found the same way); used to label every
# detection in peak_detections.csv
FAMILIES_FULL = FAMILIES + [
    ("651.2", 648.8, 652.4), ("653.2", 652.4, 654.5), ("656.2", 654.5, 657.2), ("658.9", 657.2, 661.5),
    ("663.6", 661.5, 666.0), ("667.7", 666.0, 668.5), ("669.8", 668.5, 671.3), ("672.7", 671.3, 673.9),
    ("675.2", 673.9, 676.3), ("677.4", 676.3, 679.4), ("680.4", 679.4, 682.6),
]


def curvature_z(clean):
    h = savgol_coeffs(WIN, POLY, deriv=2)
    D2 = -savgol_filter(clean, WIN, POLY, deriv=2, axis=1)
    vD = np.array([np.convolve(C.noise_var(v), h ** 2, mode="same") for v in clean])
    return D2, D2 / np.sqrt(vD)


def detect(clean, w, ok, lo=DETECT_RANGE[0], hi=DETECT_RANGE[1]):
    """Returns array of (spectrum index, position nm, z) for every detection."""
    D2, Z = curvature_z(clean)
    rows = []
    for i in np.where(ok)[0]:
        p, _ = find_peaks(Z[i], height=ZMIN)
        for c in p:
            if not (lo <= w[c] <= hi):
                continue
            y0, y1, y2 = D2[i, c - 1:c + 2]
            d = 0.5 * (y0 - y2) / (y0 - 2 * y1 + y2)
            rows.append((i, np.interp(c + d, np.arange(len(w)), w), Z[i, c]))
    return np.array(rows)


def family_of(pos, families=None):
    out = np.full(len(pos), "", dtype=object)
    for n, a, b in (FAMILIES_FULL if families is None else families):
        out[(pos >= a) & (pos < b)] = n
    return out


def occurrence(det, n_spectra=None):
    """Boolean (spectra x families): family detected in that spectrum."""
    n_spectra = C.N if n_spectra is None else n_spectra
    occ = np.zeros((n_spectra, len(FAMILIES)), bool)
    for k, (n, a, b) in enumerate(FAMILIES):
        m = (det[:, 1] >= a) & (det[:, 1] < b)
        occ[np.unique(det[m, 0].astype(int)), k] = True
    return occ


def strongest(det, lo, hi, n_spectra=None):
    """Position of the strongest detection in [lo, hi) for each spectrum (NaN if none)."""
    n_spectra = C.N if n_spectra is None else n_spectra
    out = np.full(n_spectra, np.nan); z = np.zeros(n_spectra)
    for i, p, zz in det:
        i = int(i)
        if lo <= p < hi and zz > z[i]:
            out[i] = p; z[i] = zz
    return out
