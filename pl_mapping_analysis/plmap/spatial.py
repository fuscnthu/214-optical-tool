"""Helpers that use the map layout."""
import numpy as np

from . import config as C


def neighbour_corr(values, ids):
    """Correlation between horizontally and vertically adjacent map points.
    values: one number per spectrum listed in ids (others treated as missing).
    Pure noise gives ~0; smooth spatial structure gives values close to 1."""
    G = np.full((C.NY, C.NX), np.nan); G.flat[ids] = values
    a, b = [], []
    for A_, B_ in [(G[:, :-1], G[:, 1:]), (G[:-1], G[1:])]:
        m = ~np.isnan(A_) & ~np.isnan(B_); a += list(A_[m]); b += list(B_[m])
    return np.corrcoef(a, b)[0, 1]


def neighbour_fraction(mask):
    """Among points where mask is True, fraction with at least one 4-neighbour also True,
    and the same fraction expected if the True points were placed at random."""
    G = mask.reshape(C.NY, C.NX); ids = np.where(mask)[0]; hit = 0
    for i in ids:
        y, x = divmod(i, C.NX)
        if any(0 <= y + dy < C.NY and 0 <= x + dx < C.NX and G[y + dy, x + dx]
               for dy, dx in [(-1, 0), (1, 0), (0, -1), (0, 1)]):
            hit += 1
    p = mask.mean()
    return hit / max(len(ids), 1), 1 - (1 - p) ** 4
