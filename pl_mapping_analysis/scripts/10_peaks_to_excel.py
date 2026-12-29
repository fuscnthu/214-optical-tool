"""peak_detections.csv (from 03_peak_census.py) -> Excel workbook for reading and sharing.

Sheets: explanation (what each column means), every detection (with energy as a formula),
per-group summary (counts by COUNTIF / SUM formulas), and a point x group occurrence table.

Needs outputs/tables/peak_detections.csv and outputs/cache/clean.npy.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd
from openpyxl import Workbook
from openpyxl.comments import Comment
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter as L

from plmap import config as C, io, census

raw = io.load_raw(); sat = io.saturated(raw); n_ok = int((~sat).sum())
d = pd.read_csv(io.table("peak_detections.csv"), keep_default_na=False)
F = census.FAMILIES_FULL
A = "Arial"
H = Font(name=A, bold=True, color="FFFFFF"); HF = PatternFill("solid", fgColor="2A78D6")
Nf = Font(name=A); Bf = Font(name=A, bold=True); G = Font(name=A, color="808080")
wb = Workbook()


def header(ws, cols, widths):
    for j, (c, wd) in enumerate(zip(cols, widths), 1):
        x = ws.cell(1, j, c); x.font = H; x.fill = HF
        x.alignment = Alignment(horizontal="center", wrap_text=True, vertical="center")
        ws.column_dimensions[L(j)].width = wd
    ws.row_dimensions[1].height = 32; ws.freeze_panes = "A2"


ws = wb.active; ws.title = "說明"
lines = [
    ("Peak detection 說明", True),
    ("每一行 = 在某一條光譜裡找到的一個峰（或被包住的肩峰）。同一條光譜有幾個峰就有幾行。", False),
    (f"共 {len(d):,} 個偵測，來自 {n_ok} 條光譜（扣掉 {int(sat.sum())} 條飽和光譜）。", False),
    ("", False), ("欄位", True),
    ("index：光譜編號，就是 mapping 檔裡的第幾行（從 0 算）。", False),
    (f"row / col：在地圖上的位置。row = index ÷ {C.NX} 的商，col = 餘數。", False),
    ("wavelength_nm：曲率（負的二次微分）局部最大值的位置；獨立峰就是峰頂，肩峰則是肩部最彎的地方。", False),
    ("energy_eV：= 1239.84 / 波長（公式）。", False),
    ("z：顯著性 = 曲率 ÷ 雜訊經過濾波後的標準差。z ≥ 5 才記錄。", False),
    ("group：依全部光譜的峰位置分佈，在低谷處切開的組；空白 = 不屬於任何組。", False),
    ("", False), ("其他工作表", True),
    ("各組統計：每一組的波長範圍、偵測次數、出現點數與比例（公式）。同一組在一條光譜裡偶爾有 2 個峰，所以偵測次數可能比點數多。", False),
    ("每點出現表：每個點 × 每一組，1 = 偵測到，0 = 沒有；飽和光譜留空。", False),
    ("", False), ("方法", True),
    ("Savitzky–Golay（9 通道、三次）二次微分；雜訊 σ² = 70 + 1.25 × counts。偵測次數是下限：亮的主峰旁弱峰較難看到，相距 < 2 nm 的峰算成一個。", False),
]
for k, (t, b) in enumerate(lines, 1):
    c = ws.cell(k, 1, t); c.font = Font(name=A, bold=b, size=13 if k == 1 else 11)
    c.alignment = Alignment(wrap_text=True, vertical="top")
ws.column_dimensions["A"].width = 110

ws = wb.create_sheet("全部偵測")
header(ws, ["index", "row", "col", "wavelength_nm", "energy_eV", "z", "group"], [9, 7, 7, 15, 12, 9, 11])
for r, t in enumerate(d.itertuples(index=False), 2):
    ws.cell(r, 1, int(t.index)); ws.cell(r, 2, int(t.row)); ws.cell(r, 3, int(t.col))
    ws.cell(r, 4, float(t.wavelength_nm)).number_format = "0.000"
    ws.cell(r, 5, f"=1239.84/D{r}").number_format = "0.0000"
    ws.cell(r, 6, float(t.z)).number_format = "0.00"
    ws.cell(r, 7, t.group if t.group else None)
    for j in range(1, 8):
        ws.cell(r, j).font = Nf
last = len(d) + 1
ws.auto_filter.ref = f"A1:G{last}"
ws["E1"].comment = Comment("1239.84 eV·nm = hc", "plmap")

ws3 = wb.create_sheet("每點出現表")
names = [f[0] for f in F]
header(ws3, ["index", "row", "col", "狀態"] + names + ["峰數合計"], [8, 6, 6, 8] + [8.5] * len(F) + [10])
occ = {(i, g) for i, g in zip(d["index"], d.group) if g}
for i in range(C.N):
    r = i + 2
    ws3.cell(r, 1, i); ws3.cell(r, 2, i // C.NX); ws3.cell(r, 3, i % C.NX); ws3.cell(r, 4, "飽和" if sat[i] else "")
    for k, n in enumerate(names):
        if not sat[i]:
            ws3.cell(r, 5 + k, int((i, n) in occ))
    ws3.cell(r, 5 + len(F), f"=SUM({L(5)}{r}:{L(4 + len(F))}{r})")
    for j in range(1, 6 + len(F)):
        ws3.cell(r, j).font = G if sat[i] else Nf
ws3.auto_filter.ref = f"A1:{L(5 + len(F))}{C.N + 1}"

ws2 = wb.create_sheet("各組統計", 1)
header(ws2, ["group", "下限 (nm)", "上限 (nm)", "中位位置 (nm)", "中位能量 (eV)", "偵測次數", "出現點數",
             f"佔 {n_ok} 條光譜", "z 中位數"], [11, 10, 10, 13, 13, 10, 10, 13, 10])
tot = len(F) + 3
for k, (n, a, b) in enumerate(F):
    r = k + 2; m = d.group == n; col = L(5 + k)
    vals = [n, a, b, float(d.wavelength_nm[m].median()) if m.any() else None, f"=1239.84/D{r}",
            f"=COUNTIF('全部偵測'!$G$2:$G${last},A{r})", f"=SUM('每點出現表'!{col}2:{col}{C.N + 1})",
            f"=G{r}/$B${tot + 1}", float(d.z[m].median()) if m.any() else None]
    for j, (v, fm) in enumerate(zip(vals, ["@", "0.0", "0.0", "0.00", "0.0000", "0", "0", "0.0%", "0.0"]), 1):
        c = ws2.cell(r, j, v); c.number_format = fm; c.font = Nf
ws2.cell(tot, 1, "合計（有組）").font = Bf
ws2.cell(tot, 6, f"=SUM(F2:F{len(F) + 1})").font = Bf
ws2.cell(tot + 1, 1, "有效光譜數").font = Bf
ws2.cell(tot + 1, 2, f"=COUNTIF('每點出現表'!D2:D{C.N + 1},\"<>飽和\")").font = Bf
ws2.cell(tot + 2, 1, "中位位置與 z 中位數由 Python 算好後填入；其他欄是公式。").font = G
out = io.table("peak_detections.xlsx")
wb.save(out)
print(f"written {out} (open in Excel or LibreOffice to calculate the formulas)")
