"""Shared figure style and map panels."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, ListedColormap

from . import config as C

INK, INK2, GRID, SURF, NODATA = "#0b0b0b", "#52514e", "#e4e3df", "#fcfcfb", "#e4e3df"
BLUE, ORANGE, GREEN, YELLOW = "#2a78d6", "#eb6834", "#1baf7a", "#eda100"
CAT = [BLUE, ORANGE, GREEN, YELLOW]
SEQ = LinearSegmentedColormap.from_list("blue", ["#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"])
SEQ_LIGHT = LinearSegmentedColormap.from_list("blue_l", ["#f4f8fd", "#9ec5f4", "#3987e5", "#1c5cab", "#0d366b"])
DIV = LinearSegmentedColormap.from_list("bluered", ["#104281", "#3987e5", "#cde2fb", "#f0efec",
                                                     "#f8c9c4", "#e34948", "#8f1d1c"])
ONOFF = ListedColormap([NODATA, BLUE])


def style():
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                         "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
                         "axes.titlesize": 10, "axes.titleweight": "bold", "axes.titlecolor": INK,
                         "legend.frameon": False, "axes.edgecolor": INK2, "axes.labelcolor": INK2,
                         "xtick.color": INK2, "ytick.color": INK2, "lines.linewidth": 1.6})


def grid(ax):
    ax.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)


def _frame(ax, title, fontsize):
    step = 10 if max(C.NX, C.NY) > 20 else 4
    ax.set_title(title, fontsize=fontsize)
    ax.set_xticks(range(0, C.NX, step)); ax.set_yticks(range(0, C.NY, step))
    ax.tick_params(labelsize=7)
    for s in ax.spines.values():
        s.set_visible(False)


def mark_saturated(ax, saturated, size=7):
    sr = np.argwhere(saturated.reshape(C.NY, C.NX))
    ax.scatter(sr[:, 1], sr[:, 0], marker="x", s=size, c=INK, lw=.6)


def map_panel(ax, v, title, saturated, cmap=SEQ, vmin=None, vmax=None, norm=None, label=None, mask=None,
              fontsize=9, colorbar=True):
    """One value per map point; NaN (or mask False) shown in light gray; x marks saturated points."""
    v = np.asarray(v, float).copy()
    if mask is not None:
        v[~mask] = np.nan
    ax.imshow(np.zeros((C.NY, C.NX)), cmap=ListedColormap([NODATA]))
    kw = dict(norm=norm) if norm is not None else dict(vmin=vmin, vmax=vmax)
    im = ax.imshow(np.ma.masked_invalid(v.reshape(C.NY, C.NX)), cmap=cmap, **kw)
    mark_saturated(ax, saturated)
    _frame(ax, title, fontsize)
    if colorbar:
        cb = plt.colorbar(im, ax=ax, fraction=0.07, pad=0.03); cb.outline.set_visible(False)
        cb.ax.tick_params(labelsize=7)
        if label:
            cb.set_label(label, fontsize=7.5)
    return im


def onoff_map(ax, flag, title, saturated, color=BLUE, fontsize=8.5):
    ax.imshow(flag.reshape(C.NY, C.NX).astype(int), cmap=ListedColormap([NODATA, color]), vmin=0, vmax=1)
    mark_saturated(ax, saturated, size=6)
    _frame(ax, title, fontsize)
