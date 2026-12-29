"""Cosmic-ray removal."""
import numpy as np

from . import config as C


def remove_spikes(d, k_sigma=10.0):
    """Remove cosmic rays only, leave every real line untouched.

    A run of channels is called a cosmic ray when ALL of these hold:
      * it is 1-2 channels wide and rises > k_sigma above the larger of the channels
        two steps away on each side;
      * it is sharp: its drop to the immediately adjacent channels is more than half its
        height (a real line, even a narrow one, is spread over several channels by the
        spectrometer response);
      * none of the 4 spatial neighbours shows the same feature (> 3 sigma).
    The run plus one channel on each side is replaced by linear interpolation.

    Note: comparing each channel with a 7-point running median (a common recipe) clips the
    tops of the real 3-7 nm wide lines around 630-680 nm in this data and must not be used.

    Returns the cleaned array and a boolean mask of the replaced channels.
    """
    nx, ny = C.NX, C.NY
    out = d.copy()
    mask = np.zeros(d.shape, bool)
    sig = lambda v: np.sqrt(C.READ_VAR + C.GAIN * max(v, 0))
    n, nch = d.shape
    raw = d
    for i in range(n):
        x = raw[i]
        y, xx = divmod(i, nx)
        nbs = [(y + dy) * nx + xx + dx for dy, dx in [(-1, 0), (1, 0), (0, -1), (0, 1)]
               if 0 <= y + dy < ny and 0 <= xx + dx < nx]
        for c in range(3, nch - 3):
            for L in (1, 2):
                lo = max(x[c - 2], x[c + L + 1])
                core = x[c:c + L].min()
                h = core - lo
                if h <= k_sigma * sig(lo) or x[c - 1] >= core or x[c + L] >= core:
                    continue
                if core - max(x[c - 1], x[c + L]) <= 0.5 * h:
                    continue
                nb = max(raw[j, c:c + L].min() - max(raw[j, c - 2], raw[j, c + L + 1]) for j in nbs)
                if nb >= 3 * sig(lo):
                    continue
                mask[i, c - 1:c + L + 1] = True
                break
        m = mask[i]
        if m.any():
            idx = np.arange(nch)
            out[i, m] = np.interp(idx[m], idx[~m], out[i, ~m])
    return out, mask


def count_events(mask):
    """Number of separate replaced runs."""
    m = np.c_[np.zeros(len(mask), int), mask.astype(int)]
    return int((np.diff(m, axis=1) == 1).sum())


# ---------------------------------------------------------------------------------------------
# Wide cosmic-ray tracks
#
# remove_spikes() only handles 1-2 channel spikes. A cosmic ray that crosses the CCD at an angle
# can hit 3-13 neighbouring channels with a jagged profile; remove_spikes() then interpolates
# part of it and leaves the rest (often a straight ramp). These are found by comparing every
# spectrum with the median spectrum of its 4 neighbours (scaled to the same overall level):
# a track sits > 10 sigma above that reference AND has a one-channel jump > 8 sigma that the
# reference does not have.
#
# The same test also picks up real narrow lines that are strong in one point and weak next to it,
# so candidates are listed for review (scripts/find_cosmic_tracks.py) and only the spectra you
# confirm are patched. A real line has a smooth profile over several channels; a track is jagged,
# or lies outside the emission range (e.g. 730 nm, 776 nm, < 520 nm).
# ---------------------------------------------------------------------------------------------
def neighbour_reference(X, i, w, nx=None, ny=None, scale_range=(520.0, 950.0)):
    """Median spectrum of the 4 neighbours of point i, scaled to point i's median level."""
    nx = C.NX if nx is None else nx
    ny = C.NY if ny is None else ny
    r, c = divmod(i, nx)
    G = X.reshape(ny, nx, -1)
    nb = [G[rr, cc] for rr, cc in [(r - 1, c), (r + 1, c), (r, c - 1), (r, c + 1)]
          if 0 <= rr < ny and 0 <= cc < nx]
    ref = np.median(nb, 0)
    s = (w > scale_range[0]) & (w < scale_range[1])
    return ref * np.median(X[i][s]) / max(np.median(ref[s]), 1.0)


def _track_channels(X, i, w, nx, ny, z_min=10.0, jump_min=8.0, z_edge=4.0):
    ref = neighbour_reference(X, i, w, nx, ny)
    y = X[i]
    sig = np.sqrt(C.noise_var(ref))
    z = (y - ref) / sig
    jump = (np.abs(np.diff(y)) - np.abs(np.diff(ref))) / sig[1:]
    hits = np.where((z[1:] > z_min) & (jump > jump_min))[0] + 1
    bad = np.zeros(len(y), bool)
    for h in hits:
        a = b = h
        while a > 0 and z[a - 1] > z_edge:
            a -= 1
        while b < len(y) - 1 and z[b + 1] > z_edge:
            b += 1
        bad[max(a - 1, 0):b + 2] = True
    return bad, ref, z


def find_wide_tracks(X, w, nx=None, ny=None):
    """Candidate list: (index, row, col, lowest nm, highest nm, n channels, max z)."""
    nx = C.NX if nx is None else nx
    ny = C.NY if ny is None else ny
    out = []
    for i in range(nx * ny):
        bad, _, z = _track_channels(X, i, w, nx, ny)
        if bad.any():
            out.append((i, i // nx, i % nx, float(w[bad].min()), float(w[bad].max()), int(bad.sum()),
                        float(z[bad].max())))
    return out


def patch_wide_tracks(X, indices, w, nx=None, ny=None):
    """Replace the track channels of the listed spectra by the scaled neighbour median.
    Returns the patched copy and a log of (index, lowest nm, highest nm, n channels)."""
    nx = C.NX if nx is None else nx
    ny = C.NY if ny is None else ny
    X = X.copy()
    log = []
    for i in indices:
        bad, ref, _ = _track_channels(X, i, w, nx, ny)
        if bad.any():
            X[i, bad] = ref[bad]
            log.append((int(i), float(w[bad].min()), float(w[bad].max()), int(bad.sum())))
    return X, log
