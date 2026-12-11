#!/usr/bin/env python3

import sys
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import palette as PAL

INPUT    = sys.argv[1] if len(sys.argv) > 1 else "dEel_all_cases.dat"

PANELS = [(1, "0%",   "a"),
          (4, "0.5%", "b"),
          (2, "1%",   "c"),
          (5, "1.5%", "d"),
          (3, "2%",   "e")]

XMAX          = 3.2
YMAX_FACTOR   = 1.162

CAPTION_MODE  = "none"
PANEL_LABEL   = r"$\varepsilon_{\parallel}^{\mathrm{clamp}}$ = 1%"
FULL_CAPTION  = "(b) Elastic energy vs Volume (1% strain)"

SHOW_CAPPED = False

SERIES = [
    ("Interior",        PAL.INTERIOR, "-",  "o", lambda m, t: m == "Interior"),
    ("Near-surface",    PAL.SURFACE, "--", "s", lambda m, t: m == "Surface"),
]
if SHOW_CAPPED:
    SERIES += [
        ("Surface, capped (CuSCN 51 nm)", PAL.CUSCN, ":",  "^", lambda m, t: m == "CuSCN" and t == "51"),
        ("Surface, capped (P3HT 51 nm)",  PAL.P3HT, "-.", "D", lambda m, t: m == "P3HT"  and t == "51"),
    ]

V_UNIT = 1e-21
E_UNIT = 1e-14

import figstyle as FS
FS.use()
def read_data(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            p = s.split()
            if len(p) < 7:
                continue
            rows.append(dict(material=p[0], thick=p[1], r_nm=float(p[2]),
                             case=int(p[3]), strain=p[4],
                             dE=float(p[5]), V=float(p[6])))
    return rows


def m3_slope(V, dE):
    V = np.asarray(V, float); dE = np.asarray(dE, float)
    return np.sum(V * dE) / np.sum(V * V)


def make_panel(all_rows, case, strain_label, letter):
    rows = [r for r in all_rows if r["case"] == case]
    if not rows:
        raise SystemExit(f"No rows for case {case} ({strain_label}) in {INPUT!r}")

    fig, ax = plt.subplots(figsize=(7.2, 5.4))

    ymax_needed = 0.0
    for label, color, ls, marker, sel in SERIES:
        grp = [r for r in rows if sel(r["material"], r["thick"])]
        if not grp:
            continue
        V  = np.array([r["V"]  for r in grp])
        dE = np.array([r["dE"] for r in grp])
        a  = m3_slope(V, dE)
        xline = np.array([0.0, XMAX])
        yline = a * (xline * V_UNIT) / E_UNIT
        ax.plot(xline, yline, ls=ls, color=color, lw=3.5, zorder=2)
        if label.startswith("Interior"):
            ymax_needed = max(ymax_needed, yline[-1])
        if "CuSCN" in label:
            ax.scatter(V / V_UNIT, dE / E_UNIT, marker=marker, s=62,
                       facecolor="none", edgecolor=color, linewidth=1.6,
                       zorder=4)
        else:
            ax.scatter(V / V_UNIT, dE / E_UNIT, marker=marker, s=55,
                       facecolor=color, edgecolor="white", linewidth=0.8,
                       zorder=3)

    ax.set_xlabel(r"Nucleus volume $V_\delta$ (10$^{6}$ nm$^{3}$)", fontsize=15)
    ax.set_ylabel(r"$\Delta E_\mathrm{el}$  (10$^{-14}$ J)", fontsize=15)
    ax.set_xlim(0, XMAX)
    ax.set_ylim(0, YMAX_FACTOR * ymax_needed)
    handles = []
    for label, color, ls, marker, sel in SERIES:
        if not [r for r in rows if sel(r["material"], r["thick"])]:
            continue
        open_marker = "CuSCN" in label
        handles.append(Line2D([0], [0], color=color, ls=ls, lw=2.6,
                              marker=marker, markersize=8,
                              markerfacecolor="none" if open_marker else color,
                              markeredgecolor=color if open_marker else "white",
                              markeredgewidth=1.6 if open_marker else 0.8,
                              label=label))
    fig.legend(handles=handles, bbox_to_anchor=(0.5, 0.925),
               loc="center", borderaxespad=0, ncol=1, frameon=False,
               handlelength=2.4, labelspacing=0.45, handletextpad=0.6,
               prop={"weight": "bold", "size": 13})
    ax.grid(False)

    outbase = f"Figure_2{letter}"
    fig.subplots_adjust(left=0.155, right=0.975, top=0.845, bottom=0.145)
    fig.savefig(outbase + ".png", dpi=300, facecolor="white")
    fig.savefig(outbase + ".pdf", dpi=300, facecolor="white")
    plt.close(fig)
    print(f"Wrote {outbase}.png/.eps  (case {case}, eps = {strain_label})")


def main():
    all_rows = read_data(INPUT)
    for case, strain_label, letter in PANELS:
        make_panel(all_rows, case, strain_label, letter)


if __name__ == "__main__":
    main()
