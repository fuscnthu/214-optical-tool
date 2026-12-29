"""Early, simple multi-Gaussian fit of 612-655 nm (kept because one figure panel uses it).

Rough: this fit has no broad blue component, so the
634.9 nm amplitude also absorbs the 625-635 nm shoulder and is noisy.

  linear baseline + G_a (~625 nm) + G_b (~635 nm) + G_m (main 639-645 nm) + G_r (red tail)
"""
import numpy as np
from scipy.optimize import least_squares

from . import config as C

FIT = (612, 655)
COMPS = {  # name: (centre lo, centre hi, sigma lo, sigma hi)
    "a": (624.0, 630.0, 0.6, 3.0),
    "b": (633.0, 638.0, 0.6, 3.0),
    "m": (638.5, 646.0, 1.0, 6.0),
    "r": (643.0, 662.0, 3.0, 15.0),
}


def gauss(x, A, c, s):
    return A * np.exp(-0.5 * ((x - c) / s) ** 2)


def model(p, x, names):
    y = p[0] + p[1] * (x - 630)
    for k, n in enumerate(names):
        A, c, s = p[2 + 3 * k: 5 + 3 * k]
        y = y + gauss(x, A, c, s)
    return y


def fit_one(x, y, names, sig):
    p0 = [max(y[:5].mean(), 0), 0.0]
    lo, hi = [-np.inf, -np.inf], [np.inf, np.inf]
    ymax = y.max()
    for n in names:
        c0, c1, s0, s1 = COMPS[n]
        cg = x[(x >= c0) & (x <= c1)]; yc = y[(x >= c0) & (x <= c1)]
        p0 += [max(yc.max() - y.min(), 1) * (0.3 if n in "ab" else 0.8), cg[np.argmax(yc)], (s0 + s1) / 2]
        lo += [0, c0, s0]; hi += [2 * ymax, c1, s1]
    p0 = np.clip(p0, np.array(lo) + 1e-9, np.array(hi) - 1e-9)
    res = least_squares(lambda p: (model(p, x, names) - y) / sig, p0, bounds=(lo, hi), max_nfev=4000)
    chi2 = (res.fun ** 2).sum()
    try:
        J = res.jac
        cov = np.linalg.inv(J.T @ J) * chi2 / max(len(y) - len(p0), 1)
        err = np.sqrt(np.clip(np.diag(cov), 0, None))
    except np.linalg.LinAlgError:
        err = np.full(len(p0), np.nan)
    return res.x, err, chi2


def run(clean, w, saturated):
    sel = (w >= FIT[0]) & (w <= FIT[1]); x = w[sel]; n = sel.sum()
    keys = ["Aa", "ca", "sa", "Ab", "cb", "sb", "Am", "cm", "sm", "Ar", "dBIC_a", "dBIC_b", "Aa_err", "Ab_err"]
    out = {k: np.full(C.N, np.nan) for k in keys}
    names = ["a", "b", "m", "r"]
    for i in range(C.N):
        if saturated[i]:
            continue
        y = clean[i, sel]; sig = np.sqrt(C.noise_var(y))
        p, e, chi_full = fit_one(x, y, names, sig)
        _, _, chi_noa = fit_one(x, y, ["b", "m", "r"], sig)
        _, _, chi_nob = fit_one(x, y, ["a", "m", "r"], sig)
        pen = 3 * np.log(n)
        out["dBIC_a"][i] = chi_noa - chi_full - pen
        out["dBIC_b"][i] = chi_nob - chi_full - pen
        for k, nm in enumerate(names):
            A, c, s = p[2 + 3 * k: 5 + 3 * k]
            out["A" + nm][i] = A
            if nm != "r":
                out["c" + nm][i], out["s" + nm][i] = c, s
        out["Aa_err"][i], out["Ab_err"][i] = e[2], e[5]
    return out
