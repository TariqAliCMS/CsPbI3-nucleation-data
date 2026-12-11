#!/usr/bin/env python3
import numpy as np, matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.legend_handler import HandlerTuple
INK = "#000000"
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import figstyle as _FS
_FS.use()
mpl.rcParams.update({
    "xtick.minor.width": 0.9, "ytick.minor.width": 0.9,
    "xtick.minor.size": 3.0, "ytick.minor.size": 3.0,
    "xtick.minor.top": True, "ytick.minor.right": True,
    "mathtext.fontset": "custom", "mathtext.rm": "DejaVu Sans",
    "mathtext.it": "DejaVu Sans:italic", "mathtext.bf": "DejaVu Sans:bold",
    "mathtext.default": "regular",
    "legend.frameon": False,
    "savefig.dpi": 600, "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
    "ps.fonttype": 42, "pdf.fonttype": 42,
})
def _load(material):
    rows = [l.strip().split(",") for l in open("thresholds.csv")][1:]
    rows = sorted((r for r in rows if r[0] == material), key=lambda r: float(r[1]))
    E = float(rows[0][2])
    t = np.array([float(r[1]) for r in rows])
    return E, t, np.array([float(r[10]) for r in rows]), np.array([float(r[11]) for r in rows])


_E, _t, _th, _kin = _load("P3HT")
P3HT = dict(E=_E, S=_E * _t, th=_th, kin=_kin, color="#1f2a5a", marker="D", ms=103)
_E, _t, _th, _kin = _load("CuSCN")
CuSCN = dict(E=_E, S=_E * _t, th=_th, kin=_kin, color="#e07b00", marker="^", ms=118)
C_TH  = "#2a78d6"
C_KIN = "#111827"
C_ARR = "#8a8a84"

WLO, WHI = 0.85, 1.15
YLO, YHI = 0.18, 1.42

mm = 1/25.4
fig, ax = plt.subplots(figsize=(8.3, 5.9))
ax.axhspan(WHI, YHI, color="#fbe6e6", lw=0, zorder=0)
ax.axhspan(WLO, WHI, color="#8fb5a6", alpha=0.75, lw=0, zorder=0)
ax.axhspan(YLO, WLO, color="#dbe8f8", lw=0, zorder=0)
ax.text(0.80, 0.955, "δ forms", transform=ax.transAxes, ha="center", va="top", fontsize=13, color="#b02020", weight="bold")
ax.text(0.45, 0.06, "δ suppressed", transform=ax.transAxes, ha="center", va="bottom", fontsize=13, color="#2456a8", weight="bold")
ax.text(1.2, 0.87, r"reported window ($\sim$1 %)", fontsize=13, color="#1d4a3a", va="bottom")

for d in (P3HT, CuSCN):
    for S, th, kin in zip(d["S"], d["th"], d["kin"]):
        ax.annotate("", xy=(S, kin + 0.02), xytext=(S, th - 0.02),
                    arrowprops=dict(arrowstyle="-|>", color=C_ARR, lw=1.73, mutation_scale=7), zorder=2)
    ax.scatter(d["S"], d["th"], marker=d["marker"], s=d["ms"], facecolor="white", edgecolor=C_TH, linewidth=2.3, zorder=3)
    ax.scatter(d["S"], d["kin"], marker=d["marker"], s=d["ms"], facecolor=C_KIN, edgecolor="white", linewidth=1.54, zorder=3)

ax.set_xscale("log"); ax.set_xlim(0.8, 2500); ax.set_ylim(YLO, YHI)
ax.set_xlabel(r"$S = E_{\mathrm{cap}} \times t_{\mathrm{cap}}$ (GPa·nm)")
ax.set_ylabel(r"Critical strain $\varepsilon_c$ (%)")
def _mk(marker, ms, filled, col):
    return Line2D([], [], ls="none", marker=marker, markersize=ms,
                  markerfacecolor=(col if filled else "none"),
                  markeredgecolor=("white" if filled else col),
                  markeredgewidth=(1.0 if filled else 2.2))

MAT = "#5a5a54"
h_p3ht  = (_mk("D", 10.2, False, MAT),  _mk("D", 10.2, True, MAT))
h_cuscn = (_mk("^", 10.9, False, MAT), _mk("^", 10.9, True, MAT))
h_th    = (_mk("D", 10.2, False, C_TH), _mk("^", 10.9, False, C_TH))
h_kin   = (_mk("D", 10.2, True, C_KIN), _mk("^", 10.9, True, C_KIN))
h      = [h_p3ht, h_cuscn, h_th, h_kin]
labels = ["P3HT (0.55 GPa)", "CuSCN (28.6 GPa)",
          r"zero-net-driving-force $\varepsilon_c^{\mathrm{th}}$",
          r"kinetic $\varepsilon_c^{\mathrm{kin}}$"]
fig.subplots_adjust(left=0.105, right=0.978)
ax.legend(handles=h, labels=labels,
          handler_map={tuple: HandlerTuple(ndivide=None, pad=0.4)},
          loc="lower left", bbox_to_anchor=(0, 1.015, 1.0, 0.14),
          mode="expand", ncol=2,
          frameon=False, handlelength=2.6, columnspacing=1.2,
          labelspacing=0.5, borderpad=0.0, handletextpad=0.6)
for ext in ("png", "pdf"): fig.savefig(f"Figure_4.{ext}", facecolor="white")
print("ok")
