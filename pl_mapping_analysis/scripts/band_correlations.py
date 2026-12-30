"""Correlation analysis of band intensity maps, for one or more maps.

Input: the band_intensity_<tag>.csv files written by scripts/band_analysis.py.

Two kinds of correlation (Pearson r), for the raw, arPLS and SNIP versions of every band:
  neighbour correlation  r between the values of horizontally and vertically adjacent points
                         (each pair once: left-right, upper-lower). Pure noise gives ~0, a smooth
                         spatial distribution gives values near 1. All points are used.
  between-band           r between two bands over all points (saturated spectra left out).
                         Shows whether two bands are bright in the same places.

No p-values: neighbouring points are not independent, so the usual p-values would be far too small.

Outputs (in --out)
  band_correlations.xlsx   explanation; summary tables computed with Excel CORREL formulas;
                           for every map its band intensities and its neighbour pairs
  band_correlations.csv    the same numbers in long format (map, kind, version, band_a, band_b, r, n)
  band_correlations.png    between-band matrices (maps x versions)

  python scripts/band_correlations.py --input 21x31_17h09m=outputs/bands_21x31_17h09m/band_intensity_21x31_17h09m.csv \
      --input 17x17=outputs/bands_17x17/band_intensity_17x17.csv --out outputs/correlations
"""
import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xlsxwriter
from xlsxwriter.utility import xl_rowcol_to_cell as cell, xl_col_to_name as colname

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plmap import plotting as P  # noqa: E402

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("--input", action="append", required=True, help="tag=path/to/band_intensity_<tag>.csv (repeat)")
p.add_argument("--out", default="outputs/correlations")
a = p.parse_args()
out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
VERSIONS = ["raw", "arPLS", "SNIP"]
VNAME = {"raw": "原始", "arPLS": "arPLS 後", "SNIP": "SNIP 後"}


def load(path):
    df = pd.read_csv(path)
    cols = [c for c in df.columns if c.rsplit("_", 1)[-1] in VERSIONS]
    bands = list(dict.fromkeys(c.rsplit("_", 1)[0] for c in cols))
    nx, ny = int(df.col.max()) + 1, int(df.row.max()) + 1
    return df, bands, nx, ny


def pairs(nx, ny):
    """(a, b) index pairs: left-right then upper-lower, each once."""
    out = []
    for r in range(ny):
        for c in range(nx - 1):
            out.append((r * nx + c, r * nx + c + 1))
    for r in range(ny - 1):
        for c in range(nx):
            out.append((r * nx + c, (r + 1) * nx + c))
    return np.array(out)


maps = []
for item in a.input:
    tag, path = item.split("=", 1)
    df, bands, nx, ny = load(path)
    maps.append(dict(tag=tag, df=df, bands=bands, nx=nx, ny=ny, pr=pairs(nx, ny), sat=df.saturated.values.astype(bool)))

# ---- numbers in Python (also written to the CSV, and used to check the Excel formulas)
rows = []
for m in maps:
    df, pr, ok = m["df"], m["pr"], ~m["sat"]
    for v in VERSIONS:
        for b in m["bands"]:
            x = df[f"{b}_{v}"].values.astype(float)
            rows.append((m["tag"], "neighbour", v, b, b, np.corrcoef(x[pr[:, 0]], x[pr[:, 1]])[0, 1], len(pr)))
        for i, b1 in enumerate(m["bands"]):
            for b2 in m["bands"][i + 1:]:
                x1 = df[f"{b1}_{v}"].values[ok].astype(float); x2 = df[f"{b2}_{v}"].values[ok].astype(float)
                rows.append((m["tag"], "between", v, b1, b2, np.corrcoef(x1, x2)[0, 1], int(ok.sum())))
res = pd.DataFrame(rows, columns=["map", "kind", "version", "band_a", "band_b", "r", "n"])
res.to_csv(out / "band_correlations.csv", index=False, float_format="%.4f")

# ---- figure: between-band matrices
P.style()
fig, ax = plt.subplots(len(maps), 3, figsize=(10.5, 3.3 * len(maps)), squeeze=False)
for i, m in enumerate(maps):
    for j, v in enumerate(VERSIONS):
        nb = len(m["bands"]); M = np.eye(nb)
        for _, rr in res[(res["map"] == m["tag"]) & (res.kind == "between") & (res.version == v)].iterrows():
            k1, k2 = m["bands"].index(rr.band_a), m["bands"].index(rr.band_b); M[k1, k2] = M[k2, k1] = rr.r
        im = ax[i, j].imshow(M, cmap="RdBu_r", vmin=-1, vmax=1)
        for k1 in range(nb):
            for k2 in range(nb):
                ax[i, j].text(k2, k1, f"{M[k1, k2]:.2f}", ha="center", va="center", fontsize=8,
                              color="white" if abs(M[k1, k2]) > 0.6 else P.INK)
        ax[i, j].set_xticks(range(nb)); ax[i, j].set_xticklabels(m["bands"], fontsize=8)
        ax[i, j].set_yticks(range(nb)); ax[i, j].set_yticklabels(m["bands"], fontsize=8)
        ax[i, j].set_title(f"{m['tag']} — {v}", fontsize=9)
fig.colorbar(im, ax=ax, shrink=0.6, label="Pearson r between bands")
fig.suptitle("Between-band correlation of band-integrated intensity (saturated spectra left out)", fontsize=10)
plt.savefig(out / "band_correlations.png", dpi=200, bbox_inches="tight"); plt.close()

# ---- Excel: data sheets + summary with CORREL formulas
wb = xlsxwriter.Workbook(str(out / "band_correlations.xlsx"))
F = lambda **k: wb.add_format({"font_name": "Arial", "font_size": 10, **k})
hdr = F(bold=True, font_color="white", bg_color="#2A78D6", align="center", text_wrap=True)
big = F(bold=True, font_size=13); b2f = F(bold=True); txt = F(text_wrap=True, valign="top")
rf = F(num_format="0.00", align="center"); nf = F(num_format="#,##0"); pf = F(); gray = F(font_color="#808080")

ws0 = wb.add_worksheet("說明"); ws0.set_column(0, 0, 110)
info = [("波段強度圖的相關分析", big), ("", txt), ("兩種相關（Pearson r）", b2f),
        ("相鄰相關：地圖上左右相鄰、上下相鄰的兩點配成一對（每對只算一次），算這些配對的 r。純雜訊 ≈ 0，平滑連續的分佈接近 1。用全部點。", txt),
        ("波段間相關：兩個波段的強度在所有點上的 r，看兩個波段是不是在同樣的地方亮。飽和光譜不算（飽和點排在強度工作表的最下面）。", txt),
        ("沒有附 p 值：相鄰的點彼此不獨立，一般的 p 值會小得不合理。", txt), ("", txt), ("工作表", b2f),
        ("相關係數總表：所有圖、所有版本的相鄰相關與波段間相關。數值是 Excel 的 CORREL 公式，直接算自後面的資料工作表。", txt),
        ("<圖>_強度：每一點每個波段在原始、arPLS、SNIP 三個版本的積分強度（來自 band_analysis.py）。", txt),
        ("<圖>_相鄰配對：所有相鄰配對（A 點、B 點）的強度，相鄰相關就是 A 欄和 B 欄的 CORREL。", txt), ("", txt),
        ("版本", b2f), ("原始：只扣暗計數。arPLS 後：扣掉平緩的連續背景，鼓包保留。SNIP 後：只剩比約 10 nm 窄的峰。", txt)]
for k, (t, f) in enumerate(info):
    ws0.write(k, 0, t, f)

ws = wb.add_worksheet("相關係數總表")
data_refs = {}
for m in maps:                                   # data sheets first, summary formulas refer to them
    tag, df, bands, pr, sat = m["tag"], m["df"], m["bands"], m["pr"], m["sat"]
    order = np.r_[np.where(~sat)[0], np.where(sat)[0]]
    wd = wb.add_worksheet(f"{tag}_強度"[:31])
    cols = ["index", "row", "col", "飽和"] + [f"{b}\n{VNAME[v]}" for b in bands for v in VERSIONS]
    for j, c in enumerate(cols):
        wd.write(0, j, c, hdr)
    wd.set_row(0, 32); wd.set_column(0, 3, 7); wd.set_column(4, len(cols) - 1, 12); wd.freeze_panes(1, 4)
    for rr, i in enumerate(order, 1):
        wd.write_number(rr, 0, int(df["index"][i]), pf); wd.write_number(rr, 1, int(df.row[i]), pf)
        wd.write_number(rr, 2, int(df.col[i]), pf); wd.write(rr, 3, "是" if sat[i] else "", pf)
        j = 4
        for b in bands:
            for v in VERSIONS:
                wd.write_number(rr, j, float(df[f"{b}_{v}"][i]), gray if sat[i] else nf); j += 1
    n_ok = int((~sat).sum())
    colof = {(b, v): 4 + 3 * bands.index(b) + VERSIONS.index(v) for b in bands for v in VERSIONS}
    wp = wb.add_worksheet(f"{tag}_相鄰配對"[:31])
    pcols = ["A index", "B index", "方向"] + [f"{s} {b}\n{VNAME[v]}" for s in ("A", "B") for b in bands for v in VERSIONS]
    for j, c in enumerate(pcols):
        wp.write(0, j, c, hdr)
    wp.set_row(0, 32); wp.set_column(0, 2, 8); wp.set_column(3, len(pcols) - 1, 11); wp.freeze_panes(1, 3)
    nb3 = 3 * len(bands); nh = m["ny"] * (m["nx"] - 1)
    for rr, (ia, ib) in enumerate(pr, 1):
        wp.write_number(rr, 0, int(ia), pf); wp.write_number(rr, 1, int(ib), pf); wp.write(rr, 2, "左右" if rr <= nh else "上下", pf)
        j = 3
        for idx in (ia, ib):
            for b in bands:
                for v in VERSIONS:
                    wp.write_number(rr, j, float(df[f"{b}_{v}"][idx]), nf); j += 1
    data_refs[tag] = dict(sheet_i=wd.get_name(), sheet_p=wp.get_name(), n_ok=n_ok, n_pairs=len(pr),
                          colof=colof, pcol={(b, v): 3 + 3 * bands.index(b) + VERSIONS.index(v) for b in bands for v in VERSIONS},
                          nb3=nb3)

ws.set_column(0, 0, 18); ws.set_column(1, 16, 11)
cs_ranges = []
r0 = 0
ws.write(r0, 0, "相鄰相關（全部點）", big); r0 += 1
ws.write_row(r0, 0, ["圖", "波段"] + [VNAME[v] for v in VERSIONS] + ["配對數"], hdr); r0 += 1
for m in maps:
    R = data_refs[m["tag"]]
    for b in m["bands"]:
        ws.write(r0, 0, m["tag"], pf); ws.write(r0, 1, b, pf)
        for j, v in enumerate(VERSIONS):
            ca = colname(R["pcol"][(b, v)]); cb = colname(R["pcol"][(b, v)] + R["nb3"]); n = R["n_pairs"] + 1
            ref = res[(res["map"] == m["tag"]) & (res.kind == "neighbour") & (res.version == v) & (res.band_a == b)].r.iloc[0]
            ws.write_formula(r0, 2 + j, f"=CORREL('{R['sheet_p']}'!{ca}2:{ca}{n},'{R['sheet_p']}'!{cb}2:{cb}{n})", rf, ref)
        ws.write_number(r0, 5, R["n_pairs"], pf); cs_ranges.append((r0, 2, r0, 4)); r0 += 1
r0 += 1
ws.write(r0, 0, "波段間相關（飽和光譜不算）", big); r0 += 1
for m in maps:
    R = data_refs[m["tag"]]; bands = m["bands"]; n = R["n_ok"] + 1
    ws.write(r0, 0, f"{m['tag']}（{R['n_ok']} 點）", b2f); r0 += 1
    ws.write(r0, 0, "", hdr)
    for j, v in enumerate(VERSIONS):
        ws.write(r0, 1 + j * (len(bands) + 1), VNAME[v], b2f)
    r0 += 1
    ws.write(r0, 0, "波段", hdr)
    for j, v in enumerate(VERSIONS):
        for k, b in enumerate(bands):
            ws.write(r0, 1 + j * (len(bands) + 1) + k, b, hdr)
    r0 += 1
    for k1, b1 in enumerate(bands):
        ws.write(r0, 0, b1, hdr)
        for j, v in enumerate(VERSIONS):
            for k2, b2 in enumerate(bands):
                c1 = colname(R["colof"][(b1, v)]); c2 = colname(R["colof"][(b2, v)])
                if k1 == k2:
                    val = 1.0
                else:
                    sel = res[(res["map"] == m["tag"]) & (res.kind == "between") & (res.version == v)
                              & (((res.band_a == b1) & (res.band_b == b2)) | ((res.band_a == b2) & (res.band_b == b1)))]
                    val = float(sel.r.iloc[0])
                ws.write_formula(r0, 1 + j * (len(bands) + 1) + k2,
                                 f"=CORREL('{R['sheet_i']}'!{c1}2:{c1}{n},'{R['sheet_i']}'!{c2}2:{c2}{n})", rf, val)
            cs_ranges.append((r0, 1 + j * (len(bands) + 1), r0, j * (len(bands) + 1) + len(bands)))
        r0 += 1
    r0 += 1
CS = {"type": "3_color_scale", "min_type": "num", "min_value": -1, "mid_type": "num", "mid_value": 0,
      "max_type": "num", "max_value": 1, "min_color": "#4575B4", "mid_color": "#FFFFFF", "max_color": "#D73027"}
for rng in cs_ranges:
    ws.conditional_format(*rng, CS)
wb.close()
for m in maps:
    print(f"== {m['tag']}: neighbour correlation")
    t = res[(res["map"] == m["tag"]) & (res.kind == "neighbour")].pivot(index="band_a", columns="version", values="r")
    print(t.loc[m["bands"], VERSIONS].round(2).to_string())
    print(f"== {m['tag']}: between bands")
    t = res[(res["map"] == m["tag"]) & (res.kind == "between")].assign(pair=lambda d: d.band_a + "-" + d.band_b)
    print(t.pivot(index="pair", columns="version", values="r").loc[:, VERSIONS].round(2).to_string())
print(f"written to {out}")
