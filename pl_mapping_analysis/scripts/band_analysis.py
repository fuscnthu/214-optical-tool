"""Band intensity maps with the broad band removed (arPLS and SNIP), for any map.

Steps
  1. cosmic rays: remove_spikes (1-2 channel spikes), then optionally patch the wide tracks you
     confirmed with scripts/find_cosmic_tracks.py (--patch)
  2. dark level: per-spectrum median of --dark (a range with no light)
  3. baselines on --range: arPLS (lam 1e3) and SNIP on a Savitzky-Golay-smoothed copy (5 nm)
  4. band sums for every band in --bands, for the raw, arPLS and SNIP versions

Outputs (in --out)
  band_maps_<tag>_raw.png / _arPLS.png / _SNIP.png   one map per band, colour = 1st-99th percentile
  baseline_example_<tag>.png                         one spectrum with both baselines (--example)
  baseline_removed_<tag>.xlsx                        spectra (dark-subtracted, after arPLS, after SNIP)
                                                     + band intensities, with an explanation sheet
  band_intensity_<tag>.csv                           band intensities only

Examples (the three maps analysed so far)
  python scripts/band_analysis.py --map data/mapping.txt --wl data/50g_650nm.txt --nx 21 --ny 31 \
      --range 570-1000 --dark 545-560 --bands "mX:608-637,LocX2:651-655,LocX1:664-669,GS:683-688" \
      --example 2,3 --tag 21x31_17h09m
  python scripts/band_analysis.py --map data/map_17x17.txt --wl data/50g_600nm.txt --nx 17 --ny 17 \
      --bands "mX:571-589,LocX2:606-610,LocX1:614-617,GS:633-638" --patch 51,58,247,284 \
      --example 12,1 --tag 17x17
  python scripts/band_analysis.py --map data/map_21x31_16h45m.txt --wl data/50g_600nm.txt --nx 21 --ny 31 \
      --bands "mX:570-589,LocX2:610-613,LocX1:615-618,GS:627-631" --patch 9,76,97,343,423 \
      --example 12,7 --tag 21x31_16h45m
"""
import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plmap import config as C  # noqa: E402

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("--map", required=True, help="mapping file: one spectrum per line, comma separated")
p.add_argument("--wl", required=True, help="wavelength file: one value (nm) per line")
p.add_argument("--nx", type=int, required=True, help="points per row")
p.add_argument("--ny", type=int, required=True, help="rows")
p.add_argument("--bands", required=True, help='e.g. "mX:570-589,LocX2:610-613,LocX1:615-618,GS:627-631"')
p.add_argument("--range", default="520-954.3", help="wavelength window for the baselines (nm)")
p.add_argument("--dark", default="400-490", help="range with no light, for the dark level (nm)")
p.add_argument("--patch", default="", help="indices of spectra with confirmed wide cosmic-ray tracks")
p.add_argument("--example", default="", help="row,col of the spectrum for the example figure")
p.add_argument("--tag", required=True, help="name used in the output files")
p.add_argument("--title", default="", help="map description used in figure titles")
p.add_argument("--out", default="", help="output folder (default outputs/bands_<tag>)")
a = p.parse_args()

C.set_grid(a.nx, a.ny)
from plmap import baseline, cleaning, plotting as P, spatial  # noqa: E402

NX, NY, N = a.nx, a.ny, a.nx * a.ny
B = baseline.parse_bands(a.bands)
lo, hi = map(float, a.range.split("-"))
dlo, dhi = map(float, a.dark.split("-"))
out = Path(a.out or C.ROOT / "outputs" / f"bands_{a.tag}")
out.mkdir(parents=True, exist_ok=True)
title = a.title or f"{NX}×{NY} map ({a.tag})"
P.style()

# ---- data
w = np.loadtxt(a.wl)
d = np.loadtxt(a.map, delimiter=",")
if d.shape != (N, len(w)):
    sys.exit(f"map has shape {d.shape}, expected ({N}, {len(w)})")
sat = (d >= C.SAT_LEVEL).any(1)
t = d.sum(1).reshape(NY, NX); f = t.copy(); f[1::2] = f[1::2, ::-1]
rc = lambda m: np.corrcoef(m[:-1].ravel(), m[1:].ravel())[0, 1]
print(f"{N} spectra x {len(w)} channels; saturated: {sat.sum()}; max {d.max():.0f} counts")
print(f"row-to-row correlation: file order {rc(t):.2f}, odd rows reversed {rc(f):.2f}")

X, mask = cleaning.remove_spikes(d)
nev = cleaning.count_events(mask)
print(f"cosmic rays (1-2 channels): {nev} events, {mask.sum()} channels")
patched = [int(s) for s in a.patch.split(",") if s.strip()]
X, crlog = cleaning.patch_wide_tracks(X, patched, w)
for i, l1, l2, n in crlog:
    print(f"  wide track patched: index {i} (r{i // NX} c{i % NX}) {l1:.1f}-{l2:.1f} nm, {n} channels")

dark = baseline.dark_level(X, w, dlo, dhi)
r = (w >= lo) & (w <= hi)
x = w[r]
Y = X[:, r] - dark[:, None]
BA = baseline.arpls(Y)
BS = baseline.snip(Y)
VER = [("raw", Y), ("arPLS", Y - BA), ("SNIP", Y - BS)]
sig = np.sqrt(C.noise_var(Y))
chk = (x > max(lo, min(b[1] for b in B) - 10)) & (x < max(b[2] for b in B) + 60)
neg = {}
for n, R in VER[1:]:
    z = R / sig
    neg[n] = 100 * (z[:, chk] < -3).mean()
    print(f"{n}: channels below -3 sigma {neg[n]:.2f}%, most negative {z[:, chk].min():.1f} sigma")

# ---- maps
ids = np.arange(N)
DESC = {"raw": "(dark-subtracted, no baseline)",
        "arPLS": "after arPLS baseline (λ = 10³): smooth continuum removed, broad hump kept",
        "SNIP": "after SNIP baseline (SG-smoothed, half-window 5 nm): only features narrower than ~10 nm kept"}
for tag, M in VER:
    fig, ax = plt.subplots(1, len(B), figsize=(3.3 * len(B), 2.0 + 3.4 * NY / max(NX, NY) + 0.6))
    ax = np.atleast_1d(ax)
    V = baseline.band_sums(M, x, B)
    for k, (n, b1, b2) in enumerate(B):
        v = V[k]; m = (x >= b1) & (x <= b2)
        e = np.sqrt((sig[:, m] ** 2).sum(1))
        v1, v99 = np.percentile(v, [1, 99])
        P.map_panel(ax[k], v / 1e3, f"{n}\n{b1:g}–{b2:g} nm", sat, vmin=v1 / 1e3, vmax=v99 / 1e3,
                    label="integrated counts (×10³)", fontsize=10)
        ax[k].set_xlabel("col", fontsize=8)
        if k == 0:
            ax[k].set_ylabel("row", fontsize=8)
        print(f"{tag:5s} {n:12s} median {np.median(v):9.0f}  >5σ {(v / e > 5).sum():4d}/{N}  "
              f"neighbour corr {spatial.neighbour_corr(v, ids):.2f}  max at r{v.argmax() // NX} c{v.argmax() % NX}")
    fig.suptitle(f"{title} — band-integrated PL intensity {DESC[tag]}\ncolour range = 1st–99th percentile"
                 + ("; × = saturated" if sat.any() else ""), fontsize=10)
    plt.tight_layout(); plt.savefig(out / f"band_maps_{a.tag}_{tag}.png", dpi=200); plt.close()
for tag, M in VER:
    V = baseline.band_sums(M, x, B)[:, ~sat]; Cc = np.corrcoef(V)
    print(f"{tag:5s} between bands: " + "  ".join(f"{B[i][0]}-{B[j][0]} {Cc[i, j]:.2f}"
                                                for i in range(len(B)) for j in range(i + 1, len(B))))

# ---- example spectrum
if a.example:
    er, ec = map(int, a.example.split(","))
    i = er * NX + ec; y = Y[i]
    x1 = 10 * np.floor((min(b[1] for b in B) - 10) / 10); x2 = 10 * np.ceil((max(b[2] for b in B) + 40) / 10)
    s = (x >= x1) & (x <= x2); top = y[s].max() * 1.12
    fig, ax = plt.subplots(2, 1, figsize=(10, 7.5), sharex=True, gridspec_kw=dict(height_ratios=[1.3, 1]))
    for j, (n, b1, b2) in enumerate(B):
        for k in ax:
            k.axvspan(b1, b2, color=P.GRID, zorder=0)
        ax[0].text((b1 + b2) / 2, top * (0.95 if j % 2 == 0 else 0.89), n, ha="center", fontsize=9, color=P.INK2)
    ax[0].plot(x, y, color=P.INK, lw=1.2, label=f"spectrum (point r{er} c{ec})")
    ax[0].plot(x, BA[i], color=P.BLUE, lw=1.5, label="arPLS baseline (λ = 10³)")
    ax[0].plot(x, BS[i], color=P.ORANGE, lw=1.5, label="SNIP baseline (half-window 5 nm)")
    ax[0].set_ylim(0, top); ax[0].set_ylabel("counts"); ax[0].legend(fontsize=8, loc="upper right", frameon=False)
    ax[0].set_title(f"Removing the broad band: two baselines on one spectrum ({title})", fontsize=11)
    ax[1].plot(x, y - BA[i], color=P.BLUE, lw=1.2, label="after arPLS")
    ax[1].plot(x, y - BS[i], color=P.ORANGE, lw=1.2, label="after SNIP")
    ax[1].axhline(0, color=P.INK2, lw=0.8)
    ax[1].set_ylabel("counts above baseline"); ax[1].set_xlabel("wavelength (nm)")
    ax[1].legend(fontsize=8, frameon=False); ax[1].set_xlim(x1, x2)
    for k in ax:
        P.grid(k)
    plt.tight_layout(); plt.savefig(out / f"baseline_example_{a.tag}.png", dpi=200); plt.close()
    print(f"example r{er} c{ec}: band sums raw / arPLS / SNIP")
    for n, b1, b2 in B:
        m = (x >= b1) & (x <= b2)
        print(f"  {n:12s} {y[m].sum():9.0f} {(y - BA[i])[m].sum():9.0f} {(y - BS[i])[m].sum():9.0f}")

# ---- tables
bands = {tag: baseline.band_sums(M, x, B) for tag, M in VER}
with open(out / f"band_intensity_{a.tag}.csv", "w") as fh:
    fh.write("index,row,col,saturated," + ",".join(f"{n}_{t}" for n, _, _ in B for t, _ in VER) + "\n")
    for i in range(N):
        fh.write(f"{i},{i // NX},{i % NX},{int(sat[i])}," +
                 ",".join(f"{bands[t][k, i]:.0f}" for k in range(len(B)) for t, _ in VER) + "\n")

import xlsxwriter  # noqa: E402
wb = xlsxwriter.Workbook(str(out / f"baseline_removed_{a.tag}.xlsx"), {"constant_memory": True})
F = lambda **k: wb.add_format({"font_name": "Arial", "font_size": 10, **k})
hdr = F(bold=True, font_color="white", bg_color="#2A78D6", align="center")
hsat = F(bold=True, font_color="white", bg_color="#C0392B", align="center")
num = F(num_format="0.0"); wlf = F(num_format="0.000", bold=True)
txt = F(text_wrap=True, valign="top"); big = F(bold=True, font_size=13); b2f = F(bold=True)
pf = F(); nf = F(num_format="#,##0")
ws = wb.add_worksheet("說明"); ws.set_column(0, 0, 110)
patch_txt = (f"，另外把 {len(crlog)} 條光譜中較寬、自動步驟沒清乾淨的 cosmic ray 軌跡換成上下左右 4 點的中位數光譜"
             f"（index：{'、'.join(str(c[0]) for c in crlog)}）") if crlog else ""
sat_txt = (f"紅色標題 = 飽和光譜（{sat.sum()} 條），峰頂被截平，那幾個通道的數值不可信。" if sat.any()
           else f"這份資料沒有飽和的光譜（最大 {d.max():,.0f} counts）。")
L = [(f"{title}：去除 broad band 後的資料", big), ("", txt), ("工作表", b2f),
     (f"原始光譜：去除 cosmic ray（{nev} 處，{mask.sum()} 個通道）{patch_txt}；再扣掉暗計數（{dlo:g}–{dhi:g} nm 的中位數，"
      f"約 {np.median(dark):.0f} counts）後的光譜，是兩種方法的共同起點。", txt),
     ("arPLS扣除後：原始光譜 − arPLS 基線（λ = 1000）。只扣掉很平緩的連續背景，寬鼓包保留。", txt),
     ("SNIP扣除後：原始光譜 − SNIP 基線。先用 Savitzky–Golay（9 通道、三次）平滑，再做 SNIP（半窗寬 10 通道 ≈ 5 nm），"
      "最後用未平滑的光譜去減。比約 10 nm 寬的結構都當成背景，只留窄峰。", txt),
     ("基線本身 = 原始光譜 − 扣除後（同一格相減即可）。", txt),
     ("波段強度：" + "、".join(f"{n} {b1:g}–{b2:g}" for n, b1, b2 in B) + " nm 在原始、arPLS、SNIP 三個版本的積分強度（通道加總）。", txt),
     ("", txt), ("光譜工作表的排法", b2f),
     (f"A 欄是波長（nm，{x[0]:.0f}–{x[-1]:.0f} nm，共 {len(x)} 個通道）。B 欄之後每一欄是一條光譜，共 {N} 欄。", txt),
     (f"最上面三列是 index（mapping 檔中的第幾條，從 0 算）、row（0–{NY - 1}）、col（0–{NX - 1}）。"
      f"row = index ÷ {NX} 的商，col = 餘數。", txt),
     (sat_txt, txt), ("", txt), ("關於負值", b2f),
     (f"扣完後出現小負值是正常的：基線穿過雜訊中間，剩下的部分會在 0 上下跳。低於 −3σ 的通道：arPLS {neg['arPLS']:.2f}%、"
      f"SNIP {neg['SNIP']:.2f}%（σ² = 70 + 1.25 × counts）。不要把負值截成 0，否則加總會系統性偏高。", txt),
     ("", txt), ("已知限制", b2f),
     ("SNIP 在平坦區域會稍微偏高約 0.9σ，因為它貼著平滑後光譜的底部走。", txt),
     ("坐在主峰斜坡上的肩峰會被 SNIP 削掉一部分。", txt),
     ("arPLS 在鼓包比較弱的點會跟著鼓包走一部分，在鼓包很強的點則幾乎不扣鼓包，所以不同點之間扣除的程度不完全一致。", txt)]
for k, (t_, f_) in enumerate(L):
    ws.write(k, 0, t_, f_)


def spec_sheet(name, M):
    ws = wb.add_worksheet(name); ws.set_column(0, 0, 11); ws.set_column(1, N, 8)
    for rr, (lab, fn) in enumerate([("index", lambda i: i), ("row", lambda i: i // NX), ("col", lambda i: i % NX)]):
        ws.write(rr, 0, lab, b2f)
        for i in range(N):
            ws.write_number(rr, i + 1, fn(i), hsat if sat[i] else hdr)
    for k in range(len(x)):
        ws.write_number(3 + k, 0, float(x[k]), wlf)
        for i in range(N):
            ws.write_number(3 + k, i + 1, round(float(M[i, k]), 1), num)
    ws.freeze_panes(3, 1)


spec_sheet("原始光譜", Y); spec_sheet("arPLS扣除後", Y - BA); spec_sheet("SNIP扣除後", Y - BS)
ws = wb.add_worksheet("波段強度")
cols = ["index", "row", "col", "飽和"] + [f"{n} {b1:g}–{b2:g} nm\n{v}" for n, b1, b2 in B for v in ("原始", "arPLS", "SNIP")]
hw = F(bold=True, font_color="white", bg_color="#2A78D6", align="center", text_wrap=True)
for j, c in enumerate(cols):
    ws.write(0, j, c, hw)
ws.set_row(0, 45); ws.set_column(0, 3, 7); ws.set_column(4, len(cols) - 1, 13)
for i in range(N):
    ws.write_number(i + 1, 0, i, pf); ws.write_number(i + 1, 1, i // NX, pf); ws.write_number(i + 1, 2, i % NX, pf)
    ws.write(i + 1, 3, "是" if sat[i] else "", pf)
    j = 4
    for k in range(len(B)):
        for t_, _ in VER:
            ws.write_number(i + 1, j, round(float(bands[t_][k, i]), 0), nf); j += 1
ws.freeze_panes(1, 4)
wb.close()
np.savez_compressed(out / f"arrays_{a.tag}.npz", x=x, Y=Y, BA=BA, BS=BS)
print(f"written to {out}")
