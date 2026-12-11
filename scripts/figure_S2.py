#!/usr/bin/env python3
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
from matplotlib.patches import Rectangle

import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import palette as PAL

import figstyle as FS
FS.use()
RESULTS = "dEel_method3_results.dat"
PARAMS = "../data/parameters.in"

def load_params(p):
    d = {}
    for line in open(p):
        s = line.split("#", 1)[0].strip()
        if "=" in s:
            k, v = s.split("=", 1); d[k.strip()] = float(v.strip())
    return d

def load_results(p):
    rows = []
    for line in open(p):
        s = line.strip()
        if not s or s.startswith("#"): continue
        q = s.replace("*", "").split()
        rows.append(dict(material=q[0], thick=q[1], strain=q[3], a_MJ=float(q[5])))
    return rows

def series(rows, material, thick):
    pts = sorted((float(r["strain"].rstrip("%")), r["a_MJ"])
                 for r in rows if r["material"] == material and r["thick"] == thick)
    return np.array([p[0] for p in pts]), np.array([p[1] for p in pts])

def linfit(x, y):
    B, A = np.polyfit(x, y, 1)
    return A, B

P = load_params(PARAMS)
rows = load_results(RESULTS)
dg = P["dg_chem"] / 1e6
to_SI = lambda y: y * 1e6

P3HT = list(zip(["3", "36", "51"], PAL.P3HT_RAMP))
CuSCN = list(zip(["3", "36", "51"], PAL.CUSCN_RAMP))

dg_J    = P["dg_chem"]
dn_crit = np.sqrt(16*np.pi*P["gamma"]**3 / (3*P["crit"]*P["kB"]*P["T_high"]))
ec = {}; ec_kin = {}
for m, lst in [("P3HT", P3HT), ("CuSCN", CuSCN)]:
    for th, _ in lst:
        x, y = series(rows, m, th); A, B = linfit(x, y)
        ec[(m, th)]     = (dg - A) / B
        ec_kin[(m, th)] = (dg_J - A*1e6 - dn_crit) / (B*1e6)

EXP_WINDOW = (0.85, 1.15)

figa, axa = plt.subplots(figsize=(7.4, 5.6))
dg_si = to_SI(dg)

axa.add_patch(Rectangle((EXP_WINDOW[0], 0),
                          EXP_WINDOW[1] - EXP_WINDOW[0], dg_si,
                          facecolor="#9ebdb5", edgecolor="none", zorder=0))

axa.axhline(dg_si, color="#e11d1d", lw=2.6, ls=":",
            label="Chemical driving force", zorder=3)
for th, col in P3HT:
    x, y = series(rows, "P3HT", th)
    axa.plot(x, to_SI(y), color=col, lw=3.5, ls="--", marker="D", ms=7,
             label=f"P3HT ({th} nm)", zorder=4)
for th, col in CuSCN:
    x, y = series(rows, "CuSCN", th)
    axa.plot(x, to_SI(y), color=col, lw=3.5, ls="-", marker="^", ms=7,
             label=f"CuSCN ({th} nm)", zorder=4)
axa.set_xlabel("Strain due to substrate clamping (%)", fontsize=15)
axa.set_ylabel("Strain energy per unit volume\n"
               r"of nucleus, $\Delta g_\mathrm{el}$  (J m$^{-3}$)", fontsize=15)
axa.set_xlim(0, 2.05); axa.set_ylim(0, 1.4e8)
axa.legend(fontsize=13, ncol=2, frameon=False, loc="upper left")

IN_XLIM = (0.6, 1.55)
IN_YLIM = (3.5e7, 7.2e7)
axin = axa.inset_axes([0.06, 0.40, 0.58, 0.33])
for th, col in P3HT:
    x, y = series(rows, "P3HT", th); A, B = linfit(x, y)
    xf = np.linspace(0, 2, 200)
    axin.plot(xf, to_SI(A + B * xf), color=col, lw=1.6, ls="--")
for th, col in CuSCN:
    x, y = series(rows, "CuSCN", th); A, B = linfit(x, y)
    xf = np.linspace(0, 2, 200)
    axin.plot(xf, to_SI(A + B * xf), color=col, lw=2.2, ls="-")
axin.axhline(dg_si, color="#e11d1d", lw=1.8, ls=":")
axin.set_xlim(*IN_XLIM); axin.set_ylim(*IN_YLIM)
axin.set_xticks([0.7, 0.9, 1.1, 1.3, 1.5]); axin.tick_params(labelsize=11)
axin.set_yticklabels([])

cols_map = dict([(("P3HT", t), c) for t, c in P3HT] +
                [(("CuSCN", t), c) for t, c in CuSCN])
ann = [
    ("CuSCN", "51", 6.9e7, "--"),
    ("CuSCN", "36", 3.7e7, "--"),
    ("CuSCN", "3",  6.0e7, "-"),
    ("P3HT",  "51", 6.9e7, "--"),
    ("P3HT",  "36", 5.0e7, "--"),
    ("P3HT",  "3",  3.7e7, "--"),
]
for m, th, yt, ls in ann:
    e = ec[(m, th)]; col = cols_map[(m, th)]
    line_ls = "--" if m == "P3HT" else "-"
    axin.axvline(e, color=col, lw=1.3, ls=line_ls)
    axin.text(e, yt, f"{e:.2f}%", color=col, fontsize=10.5, ha="center",
              va="center", bbox=dict(boxstyle="round,pad=0.18", fc="white",
                                     ec=col, lw=0.9))
figa.savefig("figs3a.png", bbox_inches="tight", facecolor="white")
figa.savefig("figs3a.pdf", bbox_inches="tight", facecolor="white")

from matplotlib.lines import Line2D

YMIN_B, YMAX_B = 0.12, 1.45
figb, axb = plt.subplots(figsize=(7.4, 5.6))
tP = np.array([3, 36, 51]); eP = np.array([ec[("P3HT", str(t))] for t in tP])
tC = np.array([3, 36, 51]); eC  = np.array([ec[("CuSCN", str(t))] for t in tC])
eP_kin = np.array([ec_kin[("P3HT", str(t))] for t in tP])
eC_kin = np.array([ec_kin[("CuSCN", str(t))] for t in tC])
p3ht_cols  = [c for _, c in P3HT]
cuscn_cols = [c for _, c in CuSCN]

axb.axhspan(EXP_WINDOW[1], YMAX_B,        facecolor="#fde8e8", edgecolor="none", zorder=0)
axb.axhspan(EXP_WINDOW[0], EXP_WINDOW[1], facecolor="#9ebdb5", edgecolor="none", zorder=0)
axb.axhspan(YMIN_B, EXP_WINDOW[0],        facecolor="#dbeafe", edgecolor="none", zorder=0)
axb.text(27, YMAX_B - 0.06, r"$\delta$ not kinetically suppressed",                fontsize=10, ha="center",
         color="#c0392b", fontweight="bold", va="top")
axb.text(18, 0.94, r"Reported window ($\sim$1%)",         fontsize=9.5, ha="center", color="#2d6a2d")
axb.text(16, 0.40, r"$\delta$ kinetically suppressed" "\n" r"(adopted criterion)", fontsize=10, ha="center",
         color="#1a5fb4", fontweight="bold")

C_P3HT  = PAL.P3HT
C_CuSCN = PAL.CUSCN

axb.plot(tP, eP,     color=C_P3HT, lw=2.6, ls="--", zorder=3)
axb.plot(tC, eC,     color=C_CuSCN, lw=2.8, ls="-",  zorder=3)
axb.plot(tP, eP_kin, color=C_P3HT, lw=2.0, ls=":",  zorder=3)
axb.plot(tC, eC_kin, color=C_CuSCN, lw=2.2, ls=":",  zorder=3)

for t, e in zip(tP, eP):
    axb.scatter(t, e, s=100, marker="D", zorder=6, facecolors="none", edgecolors=C_P3HT,  linewidths=1.8)
for t, e in zip(tC, eC):
    axb.scatter(t, e, s=100, marker="^", zorder=6, facecolors="none", edgecolors=C_CuSCN, linewidths=1.8)

for t, e in zip(tP, eP_kin):
    axb.scatter(t, e, color=C_P3HT,  s=100, marker="D", zorder=6, edgecolors="white", linewidths=1.3)
for t, e in zip(tC, eC_kin):
    axb.scatter(t, e, color=C_CuSCN, s=100, marker="^", zorder=6, edgecolors="white", linewidths=1.3)

ann_thermo_P = [
    (tP[0], eP[0],  ( 0,  12), "center"),
    (tP[1], eP[1],  ( 0,  12), "center"),
    (tP[2], eP[2],  ( 0,  12), "center"),
]
ann_thermo_C = [
    (tC[0], eC[0],  (16, -18), "left"),
    (tC[1], eC[1],  ( 0,  12), "center"),
    (tC[2], eC[2],  ( 0, -15), "center"),
]
ann_kin_P = [
    (tP[0], eP_kin[0], ( 0,  12), "center"),
    (tP[1], eP_kin[1], ( 0, -15), "center"),
    (tP[2], eP_kin[2], ( 0,  15), "center"),
]
ann_kin_C = [
    (tC[0], eC_kin[0], ( 0, -15), "center"),
    (tC[1], eC_kin[1], ( 0, -15), "center"),
    (tC[2], eC_kin[2], (-6, -15), "center"),
]
for t, e, xyo, ha in ann_thermo_P:
    axb.annotate(f"{e:.2f}%", (t, e), textcoords="offset points",
                 xytext=xyo, fontsize=9, color=C_P3HT,  ha=ha, fontweight="bold")
for t, e, xyo, ha in ann_thermo_C:
    axb.annotate(f"{e:.2f}%", (t, e), textcoords="offset points",
                 xytext=xyo, fontsize=9, color=C_CuSCN, ha=ha, fontweight="bold")
for t, e, xyo, ha in ann_kin_P:
    axb.annotate(f"{e:.2f}%", (t, e), textcoords="offset points",
                 xytext=xyo, fontsize=9, color=C_P3HT,  ha=ha, style="italic")
for t, e, xyo, ha in ann_kin_C:
    axb.annotate(f"{e:.2f}%", (t, e), textcoords="offset points",
                 xytext=xyo, fontsize=9, color=C_CuSCN, ha=ha, style="italic")

for t, e_th, e_kin in zip(tP, eP, eP_kin):
    axb.annotate("", xy=(t, e_kin+0.025), xytext=(t, e_th-0.025),
                 arrowprops=dict(arrowstyle="-|>", color=C_P3HT, lw=1.3, mutation_scale=8), zorder=5)
for t, e_th, e_kin in zip(tC, eC, eC_kin):
    axb.annotate("", xy=(t, e_kin+0.025), xytext=(t, e_th-0.025),
                 arrowprops=dict(arrowstyle="-|>", color=C_CuSCN, lw=1.3, mutation_scale=8), zorder=5)

axb.set_xlabel("Capping layer thickness (nm)", fontsize=15)
axb.set_ylabel(r"Critical strain  $\varepsilon_c$ (%)", fontsize=15)
axb.set_xlim(0, 57); axb.set_ylim(YMIN_B, YMAX_B)
axb.grid(False)
handles_b = [
    Line2D([0],[0], color=C_P3HT, lw=2.4, ls="--", marker="D", ms=7,
           markerfacecolor="none", markeredgecolor=C_P3HT, markeredgewidth=1.8,
           label="P3HT — thermodynamic"),
    Line2D([0],[0], color=C_CuSCN, lw=2.6, ls="-",  marker="^", ms=7,
           markerfacecolor="none", markeredgecolor=C_CuSCN, markeredgewidth=1.8,
           label="CuSCN — thermodynamic"),
    Line2D([0],[0], color=C_P3HT, lw=2.0, ls=":", marker="D", ms=7,
           markerfacecolor=C_P3HT, markeredgecolor="white", markeredgewidth=1.3,
           label=r"P3HT — kinetic ($\Delta G^*/k_BT\!\approx\!80$)"),
    Line2D([0],[0], color=C_CuSCN, lw=2.2, ls=":", marker="^", ms=7,
           markerfacecolor=C_CuSCN, markeredgecolor="white", markeredgewidth=1.3,
           label=r"CuSCN — kinetic ($\Delta G^*/k_BT\!\approx\!80$)"),
]
axb.legend(handles=handles_b, fontsize=13, frameon=False,
           loc="upper left", bbox_to_anchor=(0, -0.18), ncol=2)
figb.savefig("figs3b.png", bbox_inches="tight", facecolor="white")
figb.savefig("figs3b.pdf", bbox_inches="tight", facecolor="white")

print("Wrote figs3a.png/.eps and figs3b.png/.eps")
