"""Loading the raw files and the cached intermediate results."""
import numpy as np

from . import config as C


def load_raw():
    """Raw counts, shape (N spectra, channels)."""
    if not C.MAP_FILE.exists():
        raise FileNotFoundError(f"Mapping file not found: {C.MAP_FILE}  (see data/README.md or set PLMAP_MAP)")
    d = np.loadtxt(C.MAP_FILE, delimiter=",")
    if d.shape[0] != C.N:
        raise ValueError(f"{C.MAP_FILE} has {d.shape[0]} spectra, expected {C.N} = {C.NX} x {C.NY}")
    return d


def load_wavelength(n_channels=None):
    """Wavelength of each channel in nm (one value per line in the calibration file)."""
    if not C.WL_FILE.exists():
        raise FileNotFoundError(f"Wavelength file not found: {C.WL_FILE}  (see data/README.md or set PLMAP_WL)")
    w = np.loadtxt(C.WL_FILE)
    if n_channels is not None and len(w) != n_channels:
        raise ValueError(f"{C.WL_FILE} has {len(w)} values but each spectrum has {n_channels} channels")
    return w


def saturated(raw):
    """True for spectra with at least one clipped channel."""
    return (raw >= C.SAT_LEVEL).any(1)


def fig(name):
    C.ensure_dirs(); return C.FIG_DIR / name


def table(name):
    C.ensure_dirs(); return C.TAB_DIR / name


def cache(name):
    C.ensure_dirs(); return C.CACHE_DIR / name


def need(name, step):
    p = C.CACHE_DIR / name
    if not p.exists():
        raise FileNotFoundError(f"{p} is missing - run {step} first")
    return p


def load_all():
    """raw counts, wavelength, cleaned counts (from 00_clean.py), saturation flags."""
    raw = load_raw()
    w = load_wavelength(raw.shape[1])
    clean = np.load(need("clean.npy", "scripts/00_clean.py"))
    return raw, w, clean, saturated(raw)


def rowcol(i):
    return i // C.NX, i % C.NX
