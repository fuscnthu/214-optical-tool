"""DR/R 光譜、∂²/∂E²、∂²/∂V² 三張並排，圖標 (a)(b)(c)。"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.signal import savgol_filter

E_WIN, E_POLY = 21, 3  # 沿能量方向平滑視窗
E_RANGE = (1.50, 2.55)  # 只畫這段能量（微分仍用完整資料算，避免邊界效應）
CLIP_PCT = 98  # 色階以百分位裁切，避免離群值吃掉對比

# (輸入檔, 輸出前綴, 電壓方向平滑視窗) — 視窗依電壓取樣點數調整
DATASETS = [
    ("DR_h.xlsx", "DR_h_second_derivative", 9),  # 61 個電壓點
    ("DR2509.xlsx", "DR2509_second_derivative", 7),  # 21 個電壓點
]


def load(xlsx):
    raw = pd.read_excel(xlsx, header=None)
    V = raw.iloc[2, 1:].to_numpy(float)  # 閘極電壓 (V)
    E = raw.iloc[3:, 0].to_numpy(float)  # 光子能量 (eV)
    DR = raw.iloc[3:, 1:].to_numpy(float)  # DR/R, shape (nE, nV)
    eo, vo = np.argsort(E), np.argsort(V)  # 兩軸都排成遞增再微分
    return E[eo], V[vo], DR[np.ix_(eo, vo)]


def d2(Z, x, axis, win, poly):
    d1 = np.gradient(savgol_filter(Z, win, poly, axis=axis), x, axis=axis)
    return np.gradient(savgol_filter(d1, win, poly, axis=axis), x, axis=axis)


def panel(ax, V, Ep, Z, label, title, cbar_label):
    lim = np.percentile(np.abs(Z), CLIP_PCT)
    im = ax.pcolormesh(
        V, Ep, Z, cmap="RdBu_r", vmin=-lim, vmax=lim, shading="auto", rasterized=True
    )
    ax.set_xlabel("Gate voltage (V)")
    ax.set_ylabel("Energy (eV)")
    ax.set_title(title)
    ax.text(
        -0.16,
        1.02,
        f"({label})",
        transform=ax.transAxes,
        fontsize=15,
        fontweight="bold",
        va="bottom",
        ha="left",
    )
    plt.colorbar(im, ax=ax, label=cbar_label)


for xlsx, out, v_win in DATASETS:
    E, V, DR = load(xlsx)
    d2E = d2(DR, E, 0, E_WIN, E_POLY)
    d2V = d2(DR, V, 1, v_win, E_POLY)

    sel = (E >= E_RANGE[0]) & (E <= E_RANGE[1])  # 只顯示能量窗，色階也只用窗內資料
    fig, axes = plt.subplots(1, 3, figsize=(16, 5), constrained_layout=True)
    panel(axes[0], V, E[sel], DR[sel], "a", r"$\Delta R/R$", r"$\Delta R/R$")
    panel(
        axes[1],
        V,
        E[sel],
        d2E[sel],
        "b",
        r"$\partial^2 (\Delta R/R)/\partial E^2$",
        r"eV$^{-2}$",
    )
    panel(
        axes[2],
        V,
        E[sel],
        d2V[sel],
        "c",
        r"$\partial^2 (\Delta R/R)/\partial V^2$",
        r"V$^{-2}$",
    )
    fig.savefig(f"{out}.png", dpi=300)
    fig.savefig(f"{out}.pdf")
    plt.close(fig)

    with pd.ExcelWriter(f"{out}.xlsx") as w:
        for name, Z in (("d2_dE2", d2E), ("d2_dV2", d2V)):
            pd.DataFrame(
                Z, index=pd.Index(E, name="Energy_eV"), columns=pd.Index(V, name="Vg")
            ).to_excel(w, sheet_name=name)

    print(
        f"{xlsx}: E {E.min():.3f}-{E.max():.3f} eV, Vg {V.min():g}..{V.max():g} V"
        f" ({len(V)} pts) -> {out}.png / .pdf / .xlsx"
    )
