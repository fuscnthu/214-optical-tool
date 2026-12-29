"""Step 5: NMF, region clustering, and how the 634.9 nm peak relates to the main line.

  1. NMF, 3 components, 590-1000 nm, KL loss (8 starts, best kept). 4 or more components
     are not reproducible between starts, so 3 is used.
  2. Regions: area-normalised spectra (600-1000 nm) -> k-means, k = 4.
  3. 634.9 nm vs main line: positions from the census (step 3), splitting in meV;
     area ratio from the early Gaussian fit (step 4; rough).

Figures: fig10_nmf, fig11_clusters, fig12_peak_maps
Cache  : nmf.npz, regions.npy, peak_pairs.npz
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import warnings

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from scipy.optimize import nnls
from scipy.stats import linregress
from sklearn.cluster import KMeans
from sklearn.decomposition import NMF

from plmap import config as C, io, census
from plmap import plotting as P

warnings.filterwarnings("ignore")
NMF_RANGE = (590, 1000)
REGION_RANGE = (600, 1000)

if __name__ == "__main__":
    raw, w, clean, sat = io.load_all()
    ok = ~sat

    # 1. NMF
    sel = (w >= NMF_RANGE[0]) & (w <= NMF_RANGE[1]); ws = w[sel]
    X = np.clip(clean[:, sel], 0, None)
    best = None
    for seed in range(8):
        m = NMF(3, init="nndsvda" if seed == 0 else "random", random_state=seed, beta_loss="kullback-leibler",
                solver="mu", max_iter=2000, tol=1e-6).fit(X[ok])
        if best is None or m.reconstruction_err_ < best.reconstruction_err_:
            best = m
    H = best.components_
    order = np.argsort([ws[np.argmax(h)] for h in H])            # by peak position: ~641, ~643.7, ~653
    H = H[[order[0], order[2], order[1]]]                        # A: 641 line, B: red band, C: 643.7 line
    W = np.array([nnls(H.T, x)[0] for x in X])                   # all spectra, saturated ones too
    Cc = W * H.sum(1); F = Cc / Cc.sum(1, keepdims=True)
    np.savez(io.cache("nmf.npz"), W=W, H=H, F=F)
    R = W[ok] @ H; Xo = X[ok]
    r2 = 1 - ((Xo - R) ** 2).sum() / ((Xo - Xo.mean(0)) ** 2).sum()
    print(f"NMF (3 components): {100 * r2:.1f}% of variance; median share A {np.median(F[ok, 0]):.2f}, "
          f"max share B {F[ok, 1].max():.2f}, max share C {F[ok, 2].max():.2f}")

    # 2. regions
    sel2 = (w >= REGION_RANGE[0]) & (w <= REGION_RANGE[1])
    Xn = np.clip(clean[:, sel2], 0, None); Xn = Xn / Xn.sum(1, keepdims=True)
    Xn = Xn / Xn[ok].std(0).max()                                # one common factor, for numerical scale only
    L = np.full(C.N, -1); L[ok] = KMeans(4, n_init=30, random_state=0).fit(Xn[ok]).labels_
    np.save(io.cache("regions.npy"), L)
    G = L.reshape(C.NY, C.NX); same = tot = 0
    for A_, B_ in [(G[:, :-1], G[:, 1:]), (G[:-1], G[1:])]:
        mm = (A_ >= 0) & (B_ >= 0); same += (A_[mm] == B_[mm]).sum(); tot += mm.sum()
    print(f"regions: sizes {np.bincount(L[L >= 0])}, neighbours in the same region {same / tot:.2f}")

    # 3. 634.9 nm vs main line
    det = np.load(io.need("census_det.npy", "scripts/03_peak_census.py"))
    g = np.load(io.need("gauss_fit.npz", "scripts/04_gauss_fit.py"))
    E = lambda l: C.HC / l
    B = census.strongest(det, 633, 636.3); M = census.strongest(det, 639.3, 642.5); M2 = census.strongest(det, 639.3, 646.7)
    spl = 1000 * (E(B) - E(M))
    areaB = g["Ab"] * g["sb"] * np.sqrt(2 * np.pi); areaM = g["Am"] * g["sm"] * np.sqrt(2 * np.pi)
    ratio = np.where(~np.isnan(B), areaB / areaM, np.nan)
    np.savez(io.cache("peak_pairs.npz"), B=B, M=M, M2=M2, spl=spl, ratio=ratio)
    both = ~np.isnan(B) & ~np.isnan(M)
    lr = linregress(M[both], B[both])
    print(f"634.9 and 641 nm both detected: {both.sum()} spectra; splitting median {np.median(spl[both]):.1f} meV "
          f"(IQR {np.percentile(spl[both], 25):.1f}-{np.percentile(spl[both], 75):.1f}); "
          f"slope of 634.9 vs 641 position {lr.slope:.2f} ± {lr.stderr:.2f}; "
          f"r(splitting, 641 position) {np.corrcoef(spl[both], M[both])[0, 1]:.2f}")

    # Figures
    P.style()
    occ = np.load(io.need("census_occ.npy", "scripts/03_peak_census.py"))

    # Fig 10: NMF
    names = ["A: 641 + 635 nm lines, broad 700–950 nm", "B: red band ~653 nm", "C: 643.7 nm line"]
    fig = plt.figure(figsize=(6.8, 6.6), constrained_layout=True)
    gs = fig.add_gridspec(3, 3, height_ratios=[1, 0.12, 1.1])
    ax = fig.add_subplot(gs[0, :2]); az = fig.add_subplot(gs[0, 2])
    for j in range(3):
        ax.plot(ws, H[j] / H[j].max(), color=P.CAT[j]); az.plot(ws, H[j] / H[j].max(), color=P.CAT[j])
    ax.set_xlim(600, 1000); ax.set_ylim(0, 1.08); P.grid(ax)
    ax.set_xlabel("Wavelength (nm)"); ax.set_ylabel("Normalised intensity")
    ax.set_title(f"NMF components (3, {100 * r2:.1f}% of variance)")
    az.set_xlim(625, 675); az.set_ylim(0, 1.08); P.grid(az); az.set_xlabel("Wavelength (nm)"); az.set_title("625–675 nm")
    lg = fig.add_subplot(gs[1, :]); lg.axis("off")
    for j in range(3):
        lg.plot([], [], color=P.CAT[j], label=names[j])
    lg.legend(loc="center", ncol=3, fontsize=7.5, handlelength=1.5, columnspacing=1.2)
    for j in range(3):
        P.map_panel(fig.add_subplot(gs[2, j]), 100 * np.where(ok, F[:, j], np.nan), "ABC"[j] + " share of emission",
                    sat, vmin=0, vmax=100, label="%")
    fig.savefig(io.fig("fig10_nmf.png"), dpi=170); plt.close(fig)

    # Fig 11: regions. Name each cluster from its average spectrum.
    pk = (w > 620) & (w < 690); desc = {}
    for c in range(4):
        sp = clean[L == c].mean(0); pkw = w[pk][np.argmax(sp[pk])]
        rows = np.where(L == c)[0] // C.NX
        desc[c] = ("Red-band dominant" if pkw > 652 else "641 nm line dominant" if pkw < 642
                   else "643.7 nm bright spot" if rows.mean() > 15 else "Top-left, 645–650 nm")
    names4 = ["641 nm line dominant", "Red-band dominant", "643.7 nm bright spot", "Top-left, 645–650 nm"]
    order4 = sorted(range(4), key=lambda c: names4.index(desc[c]))
    fig = plt.figure(figsize=(6.8, 6.6), constrained_layout=True)
    gs = fig.add_gridspec(2, 4, height_ratios=[1.1, 1])
    ax = fig.add_subplot(gs[0, :])
    for k, c in enumerate(order4):
        sp = clean[L == c].mean(0); bl = np.median(sp[(w > 600) & (w < 612)])
        ax.plot(w, (sp - bl) / (sp - bl)[pk].max(), color=P.CAT[k], label=f"{desc[c]} ({(L == c).sum()} pts)")
    ax.set_xlim(615, 700); ax.set_ylim(-0.02, 1.08); P.grid(ax)
    ax.set_xlabel("Wavelength (nm)"); ax.set_ylabel("Peak-normalised counts"); ax.legend(loc="upper right", fontsize=8)
    ax.set_title("Average spectrum of each region (k-means, 4 groups)")
    for k, c in enumerate(order4):
        P.onoff_map(fig.add_subplot(gs[1, k]), L == c, f"{desc[c]}\n{(L == c).sum()} pts", sat, color=P.CAT[k], fontsize=8)
    fig.savefig(io.fig("fig11_clusters.png"), dpi=170); plt.close(fig)
    fam = [n for n, *_ in census.FAMILIES]
    for c in order4:
        mm = L == c
        print(f"  region '{desc[c]}': {mm.sum()} pts, 634.9 nm in {100 * occ[mm, fam.index('634.9')].mean():.0f}%, "
              f"~625 nm satellite in {100 * occ[mm, fam.index('625 sat.')].mean():.0f}%")

    # Fig 12: positions, splitting, (early) area ratio
    fig = plt.figure(figsize=(6.8, 6.4), constrained_layout=True)
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 0.95])
    P.map_panel(fig.add_subplot(gs[0, 0]), M2, "Main line position", sat, vmin=640.5, vmax=645.5, label="nm")
    P.map_panel(fig.add_subplot(gs[0, 1]), B, "634.9 nm peak position", sat, vmin=634.0, vmax=635.8, label="nm")
    splm = np.where(both, spl, np.nan)
    P.map_panel(fig.add_subplot(gs[0, 2]), splm, "Splitting 634.9 – 641 nm", sat, vmin=16.5, vmax=21, label="meV")
    P.map_panel(fig.add_subplot(gs[1, 0]), np.log10(ratio), "Area ratio 634.9 / main", sat, cmap=P.DIV,
                norm=TwoSlopeNorm(0, -1.2, 1.2), label="log10 ratio")
    ax = fig.add_subplot(gs[1, 1:])
    ax.scatter(M[both], spl[both], s=10, color=P.BLUE, alpha=.7, edgecolors=P.SURF, linewidths=.4)
    rr = np.corrcoef(M[both], spl[both])[0, 1]
    ax.set_xlabel("641 nm line position (nm)"); ax.set_ylabel("Splitting (meV)"); P.grid(ax)
    ax.set_title(f"Splitting vs main line position, r = {rr:.2f} ({both.sum()} pts)", fontsize=9)
    fig.savefig(io.fig("fig12_peak_maps.png"), dpi=170); plt.close(fig)
