"""Step 3: model-free peak census (see plmap/census.py for the method).

Figure : fig17_peak_census_625_648 (position histogram + one occurrence map per group)
Tables : peak_detections.csv (every detection 600-1000 nm with its group, if any)
Cache  : census_det.npy, census_occ.npy
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import matplotlib.pyplot as plt

from plmap import config as C, io, census
from plmap import plotting as P
from plmap.spatial import neighbour_fraction

if __name__ == "__main__":
    raw, w, clean, sat = io.load_all()
    ok = ~sat; N = ok.sum()
    det = census.detect(clean, w, ok)
    fam = census.family_of(det[:, 1])
    occ = census.occurrence(det)
    np.save(io.cache("census_det.npy"), det); np.save(io.cache("census_occ.npy"), occ)
    with open(io.table("peak_detections.csv"), "w") as f:
        f.write("index,row,col,wavelength_nm,z,group\n")
        for (i, p, z), fm in zip(det, fam):
            f.write(f"{int(i)},{int(i) // C.NX},{int(i) % C.NX},{p:.3f},{z:.2f},{fm}\n")

    pos = det[:, 1]
    print(f"{len(det)} detections in {N} unsaturated spectra")
    for a, b in [(600, 620), (620, 649), (649, 700), (700, 1000)]:
        mm = (pos >= a) & (pos < b)
        print(f"  {a}-{b} nm: {mm.sum()} detections")
    print("group      points (share)   position             neighbour fraction (random)")
    for k, (n, a, b) in enumerate(census.FAMILIES):
        mm = (pos >= a) & (pos < b); cnt = occ[ok, k].sum()
        nf, rnd = neighbour_fraction(occ[:, k])
        print(f"{n:9s} {cnt:4d} ({100 * cnt / N:4.1f}%)   {pos[mm].mean():.2f} ± {pos[mm].std():.2f} nm    {nf:.2f} ({rnd:.2f})")
    print("adjacent groups seen in the same spectrum (both / smaller group):")
    for k in range(len(census.FAMILIES) - 1):
        both = (occ[:, k] & occ[:, k + 1]).sum(); sm = min(occ[:, k].sum(), occ[:, k + 1].sum())
        print(f"  {census.FAMILIES[k][0]} / {census.FAMILIES[k + 1][0]}: {both} ({both / max(sm, 1):.2f})")
    cnt = occ[ok].sum(1)
    print("groups per spectrum:", {k: int((cnt == k).sum()) for k in range(cnt.max() + 1)})
    names = [n for n, *_ in census.FAMILIES]
    j1, j2 = names.index("634.9"), names.index("641.1")
    print("spectra with both 634.9 and 641.1 nm:", int((occ[ok, j1] & occ[ok, j2]).sum()))
    first5 = occ[ok][:, :5]
    only = (first5[:, j1] & first5[:, j2] & (first5.sum(1) == 2)).sum()
    print("spectra whose only lines in 623-643 nm are 634.9 and 641.1 nm:", int(only))

    # satellite: energy offset from its parent line (624.9 nm goes with 641 nm, 627.1 nm with 644 nm)
    E = lambda l: C.HC / l
    for (a0, a1), (m0, m1), lab in [((623.3, 626.3), (639.3, 642.5), "~624.9 vs 641"),
                                    ((626.3, 628.5), (643.3, 645.0), "~627.1 vs 644")]:
        s = census.strongest(det, a0, a1); mline = census.strongest(det, m0, m1)
        both = ~np.isnan(s) & ~np.isnan(mline)
        off = 1000 * (E(s[both]) - E(mline[both]))
        print(f"satellite {lab} nm: {both.sum()} spectra, offset {off.mean():.1f} ± {off.std():.1f} meV")
    s = census.strongest(det, 623.3, 628.5); mline = census.strongest(det, 639.3, 646.7)
    print(f"~625 nm satellite seen without any main line: {int((~np.isnan(s) & np.isnan(mline)).sum())} spectra")

    # figure
    P.style()
    F = census.FAMILIES
    fig = plt.figure(figsize=(6.8, 7.6), constrained_layout=True)
    gs = fig.add_gridspec(4, 4, height_ratios=[1.1, 0.07, 1, 1])
    ax = fig.add_subplot(gs[0, :])
    ax.hist(pos[(pos >= 620) & (pos <= 649)], bins=np.arange(620, 649.01, 0.25), color=P.BLUE, lw=0)
    ax.set_xlim(620, 649); ax.set_ylim(0, 215); ax.grid(True, axis="y", color=P.GRID, lw=.6); ax.set_axisbelow(True)
    for k, (n, a, b) in enumerate(F):
        mm = (pos >= a) & (pos < b)
        ax.text(np.median(pos[mm]), 0.97 if k % 2 == 0 else 0.83, f"{n}\n{occ[ok, k].sum()} pts",
                transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=7.3, color=P.INK)
    ax.set_xlabel("Peak position (nm)"); ax.set_ylabel("Detections per 0.25 nm")
    ax.set_title(f"Peaks and shoulders, 625–648 nm, in {N} spectra (curvature > 5σ)")
    lg = fig.add_subplot(gs[1, :]); lg.axis("off")
    lg.text(0.5, 0.5, "Maps below: blue = detected, gray = not detected, × = saturated (skipped)",
            ha="center", va="center", fontsize=8, color=P.INK2, transform=lg.transAxes)
    for k, (n, a, b) in enumerate(F):
        c = occ[ok, k].sum()
        label = "~625 nm satellite" if "sat" in n else f"{n} nm"
        P.onoff_map(fig.add_subplot(gs[2 + k // 4, k % 4]), occ[:, k], f"{label}\n{c} pts ({100 * c / N:.0f}%)", sat)
    fig.savefig(io.fig("fig17_peak_census_625_648.png"), dpi=170); plt.close(fig)
