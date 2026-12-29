"""Removing the broad band under the narrow lines.

Two baselines, both computed per spectrum on a wavelength window (channels as the x unit):

arPLS (asymmetrically reweighted penalised least squares), lam = 1e3
    Removes only the slowly varying continuum. Broad humps tens of nm wide stay in the data.

SNIP on a Savitzky-Golay-smoothed copy, half-window 10 channels (~5 nm)
    Everything wider than ~10 nm counts as background, so only narrow lines remain.
    SNIP replaces each point by min(point, mean of the points k channels away), so the baseline
    never lies above the spectrum it is computed on. On the raw spectrum it follows the noise
    minima (+2 sigma bias). With pybaselines' own moving-average smoothing it fills the narrow
    valleys between lines and goes above the data there (down to -20 sigma). Smoothing with
    Savitzky-Golay (9 channels, cubic) first, then subtracting the baseline from the unsmoothed
    spectrum, keeps the valleys: worst residual about -4 sigma, flat-region bias about +0.9 sigma.

Small negative values after subtraction are noise around zero and must not be clipped.
"""
import numpy as np
from pybaselines import Baseline
from scipy.signal import savgol_filter

ARPLS_LAM = 1e3
SNIP_HALF_WINDOW = 10      # channels (~5 nm with a 50 g/mm grating)
SG_WINDOW, SG_ORDER = 9, 3


def dark_level(X, w, lo, hi):
    """Per-spectrum dark offset: median of a wavelength range with no light."""
    return np.median(X[:, (w > lo) & (w < hi)], axis=1)


def arpls(Y, lam=ARPLS_LAM):
    bl = Baseline(x_data=np.arange(Y.shape[1]))
    return np.array([bl.arpls(y, lam=lam)[0] for y in Y])


def snip(Y, half_window=SNIP_HALF_WINDOW, sg_window=SG_WINDOW, sg_order=SG_ORDER):
    bl = Baseline(x_data=np.arange(Y.shape[1]))
    return np.array([bl.snip(savgol_filter(y, sg_window, sg_order), max_half_window=half_window,
                             decreasing=True, smooth_half_window=0)[0] for y in Y])


def band_sums(M, x, bands):
    """Integrated counts (channel sum) of every band. bands: list of (name, lo, hi) in nm."""
    return np.array([M[:, (x >= a) & (x <= b)].sum(1) for _, a, b in bands])


def parse_bands(text):
    """'mX:570-589,LocX2:610-613' -> [('mX', 570.0, 589.0), ('LocX2', 610.0, 613.0)]"""
    out = []
    for item in text.split(","):
        name, rng = item.split(":")
        a, b = rng.split("-")
        out.append((name.strip(), float(a), float(b)))
    return out
