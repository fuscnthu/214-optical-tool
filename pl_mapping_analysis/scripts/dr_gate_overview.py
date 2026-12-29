"""Gate-dependent differential reflectance (DR): quick overview.

Input: a table whose first column is the photon energy (eV) and whose other columns are DR spectra
at successive gate voltages (CSV, tab-separated text, or the first sheet of an .xlsx; non-numeric
header rows are skipped). Gate voltages are given with --vmin/--vstep.

Output: dr_overview.png with (1) the DR map vs energy and gate voltage, (2) its second derivative
(resonances stand out as bands), (3) line cuts every --cut volts, and a printed list of the dips
(local minima of the smoothed DR) per gate voltage in --erange.

On DR.xlsx (-5 to 15 V in 0.5 V steps): a sharp resonance at 2.037 eV below ~8 V that fades and
shifts up (to ~2.044 eV) at higher gate voltage, and a broad one near 2.016 eV that appears above
~10 V and moves to ~2.004 eV at 15 V; around 2.08 eV only a weak, broad shoulder above ~10 V.

  python scripts/dr_gate_overview.py DR.xlsx --vmin -5 --vstep 0.5
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.signal import savgol_filter, find_peaks

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("table"); p.add_argument("--vmin", type=float, default=-5.0); p.add_argument("--vstep", type=float, default=0.5)
p.add_argument("--erange", default="1.85-2.20"); p.add_argument("--cut", type=float, default=2.0)
p.add_argument("--out", default="dr_overview.png")
a = p.parse_args()

f = Path(a.table)
if f.suffix.lower() in (".xlsx", ".xls"):
    df = pd.read_excel(f, header=None)
else:
    df = pd.read_csv(f, header=None, sep=None, engine="python")
df = df.apply(pd.to_numeric, errors="coerce").dropna(axis=1, how="all").dropna(axis=0, how="any")
A = df.to_numpy(float)
if not (0.5 < np.median(A[:, 0]) < 5):          # an index column in front of the energy
    A = A[:, 1:]
A = A[np.argsort(A[:, 0])]
E, D = A[:, 0], A[:, 1:]
V = a.vmin + a.vstep * np.arange(D.shape[1])
e1, e2 = map(float, a.erange.split("-"))
s = (E > e1) & (E < e2)
Ds = savgol_filter(D, 11, 3, axis=0)
d2 = savgol_filter(D, 25, 3, deriv=2, axis=0)
print(f"{D.shape[1]} gate voltages {V[0]:g}..{V[-1]:g} V, {len(E)} energies {E[0]:.3f}..{E[-1]:.3f} eV")
for j, v in enumerate(V):
    pk, _ = find_peaks(-Ds[s, j], prominence=0.002)
    print(f"V = {v:5.1f}  dips at " + ", ".join(f"{E[s][k]:.3f}" for k in pk))

fig, ax = plt.subplots(1, 3, figsize=(15, 5))
im = ax[0].pcolormesh(V, E[s], Ds[s], shading="auto", cmap="viridis"); plt.colorbar(im, ax=ax[0])
ax[0].set_title("DR (smoothed)"); ax[0].set_xlabel("gate voltage (V)"); ax[0].set_ylabel("energy (eV)")
lim = np.percentile(np.abs(d2[s]), 98)
im = ax[1].pcolormesh(V, E[s], d2[s], shading="auto", cmap="RdBu_r", vmin=-lim, vmax=lim); plt.colorbar(im, ax=ax[1])
ax[1].set_title("d²DR/dE² (dips = red)"); ax[1].set_xlabel("gate voltage (V)")
step = max(1, int(round(a.cut / a.vstep)))
for k, j in enumerate(range(0, len(V), step)):
    ax[2].plot(E[s], Ds[s, j] - 0.012 * k, label=f"{V[j]:g} V")
ax[2].set_xlabel("energy (eV)"); ax[2].set_title("line cuts (offset)"); ax[2].legend(fontsize=7)
plt.tight_layout(); plt.savefig(a.out, dpi=150)
print(f"written {a.out}")
