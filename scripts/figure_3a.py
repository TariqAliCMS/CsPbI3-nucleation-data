#!/usr/bin/env python3

import sys
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import palette as PAL

RESULTS = "dEel_method3_results.dat"
PARAMS  = "../data/parameters.in"
OUTBASE = "Figure_3"

PANEL_LABEL = "(a)"
XMAX        = 2.0
MARKER_EPS  = [0.0, 0.5, 1.0, 1.5, 2.0]
EXP_WINDOW  = (0.85, 1.15)
C_CHEM = "#e53935"

import figstyle as FS
FS.use()
def load_params(path):
    p = {}
    for line in open(path):
        s = line.split("#", 1)[0].strip()
        if "=" in s:
            k, v = s.split("=", 1)
            p[k.strip()] = float(v.strip())
    return p


def load_results(path):
    rows = []
    for line in open(path):
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        p = s.replace("*", "").split()
        rows.append(dict(material=p[0], thick=p[1], case=int(p[2]),
                         strain=p[3], a_MJ=float(p[5])))
    return rows


def linfit(rows, material):
    pts = sorted((float(r["strain"].rstrip("%")), r["a_MJ"])
                 for r in rows if r["material"] == material)
    x = np.array([p[0] for p in pts])
    y = np.array([p[1] for p in pts])
    B, A = np.polyfit(x, y, 1)
    return A, B, x, y


def main():
    P    = load_params(PARAMS)
    rows = load_results(RESULTS)
    dg   = P["dg_chem"] / 1e7

    def to_units(a_MJ):
        return a_MJ / 10.0

    series = [
        ("Interior", PAL.INTERIOR, "o", "Interior"),
        ("Near-surface",  PAL.SURFACE, "s", "Surface"),
    ]

    fig, ax = plt.subplots(figsize=(7.2, 5.4))
    epsline = np.linspace(0, XMAX, 400)
    epsc = {}

    for label, color, marker, key in series:
        A, B, xdat, ydat = linfit(rows, key)
        epsc[key] = (P["dg_chem"] / 1e6 - A) / B
        Au, Bu = to_units(A), to_units(B)
        ax.plot(epsline, Au + Bu * epsline, "-", color=color, lw=3.5,
                label=label, zorder=3)
        ax.scatter(MARKER_EPS, [Au + Bu * e for e in MARKER_EPS],
                   color=color, marker=marker, s=55, zorder=5,
                   edgecolor="white", linewidth=0.8)

    ax.axhline(dg, color=C_CHEM, ls=":", lw=3.5,
               label=r"$|\Delta g_{\mathrm{chem}}|$", zorder=2)

    ymax = 9.5
    ax.set_ylim(0, ymax)
    ax.set_xlim(-0.05, XMAX + 0.12)

    ax.add_patch(plt.Rectangle((EXP_WINDOW[0], 0),
                               EXP_WINDOW[1] - EXP_WINDOW[0], dg,
                               facecolor="#9ebdb5", edgecolor="none",
                               zorder=0))

    ci, cs = PAL.INTERIOR, PAL.SURFACE
    ax.plot([epsc["Interior"]] * 2, [0, dg], color=ci, ls="--", lw=2.2, zorder=4)
    ax.plot([epsc["Surface"]] * 2,  [0, dg], color=cs, ls="--", lw=2.2, zorder=4)
    ax.text(epsc["Interior"] - 0.04, dg * 1.06,
            rf"$\varepsilon_c \approx {epsc['Interior']:.2f}\%$",
            fontsize=13, color=PAL.INTERIOR, va="bottom", ha="right",
            bbox=dict(boxstyle="round,pad=0.18", facecolor="white",
                      edgecolor="black", alpha=1.0, linewidth=1.0))
    ax.text(epsc["Surface"] + 0.04, dg * 0.88,
            rf"$\varepsilon_c \approx {epsc['Surface']:.2f}\%$",
            fontsize=13, color=cs, va="top", ha="left",
            bbox=dict(boxstyle="round,pad=0.18", facecolor="white",
                      edgecolor=cs, alpha=1.0, linewidth=1.0))

    ax.set_xlabel(r"Clamping strain  $\varepsilon$ (%)", fontsize=15,
                  fontweight="bold")
    ax.set_ylabel(r"$\Delta g_{\mathrm{el}}$  (10$^{7}$ J m$^{-3}$)",
                  fontsize=15, fontweight="bold", labelpad=6)
    ax.set_xticks([0, 0.5, 1.0, 1.5, 2.0])

    handles = [
        Patch(facecolor="#9ebdb5", edgecolor="none",
              label=r"Reported $\varepsilon \approx 1\%$"),
        plt.Line2D([0], [0], color=PAL.INTERIOR, lw=3.5,
                   label="Interior"),
        plt.Line2D([0], [0], color=PAL.SURFACE, lw=3.5,
                   label="Near-surface"),
        plt.Line2D([0], [0], color=C_CHEM, lw=3.5, ls=":",
                   label=r"$|\Delta g_{\mathrm{chem}}|$"),
    ]
    ax.legend(handles=handles, loc="upper left", fontsize=13,
              frameon=False)
    ax.grid(False)


    fig.subplots_adjust(left=0.20)
    fig.savefig(OUTBASE + ".png", bbox_inches="tight", pad_inches=0.15,
                facecolor="white")
    fig.savefig(OUTBASE + ".pdf", bbox_inches="tight", pad_inches=0.15,
                facecolor="white")
    print(f"Wrote {OUTBASE}.png and {OUTBASE}.eps")
    print(f"  interior eps_c = {epsc['Interior']:.3f}%   "
          f"surface eps_c = {epsc['Surface']:.3f}%")


if __name__ == "__main__":
    main()
