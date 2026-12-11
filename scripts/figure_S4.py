#!/usr/bin/env python3

import sys
from collections import OrderedDict

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import LogLocator, NullFormatter

import matplotlib as mpl

import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import palette as PAL

import figstyle as FS
FS.use()
INK   = PAL.INK
BLUE  = PAL.SURFACE
GREEN = "#4d4d4d"
RED   = "#1a1a1a"
GREY  = "#8C8C8C"

CFG_STYLE = OrderedDict([
    (("Surface",  "bare"), (BLUE,      "Surface, no cap",  7.2,  8, True)),
    (("P3HT",     "3"),    (PAL.P3HT_RAMP[0], "P3HT 3 nm",        5.6,  4, False)),
    (("P3HT",     "36"),   (PAL.P3HT_RAMP[1], "P3HT 36 nm",       4.8,  5, False)),
    (("P3HT",     "51"),   (PAL.P3HT_RAMP[2], "P3HT 51 nm",       3.8,  6, False)),
    (("CuSCN",    "3"),    (PAL.CUSCN_RAMP[0], "CuSCN 3 nm",       5.6,  4, False)),
    (("CuSCN",    "36"),   (PAL.CUSCN_RAMP[1], "CuSCN 36 nm",      6.2,  3, False)),
    (("CuSCN",    "51"),   (PAL.CUSCN_RAMP[2], "CuSCN 51 nm",      5.0,  5, False)),
    (("Interior", "bare"), (PAL.INTERIOR, "Interior",         3.6,  7, False)),
])

LEGEND_ORDER = [("Interior", "bare"), ("Surface", "bare"),
                ("CuSCN", "3"), ("CuSCN", "36"), ("CuSCN", "51"),
                ("P3HT", "3"), ("P3HT", "36"), ("P3HT", "51")]

STRAIN_MARKER = OrderedDict([("0%", "o"), ("0.5%", "D"), ("1%", "s"),
                             ("1.5%", "v"), ("2%", "^")])


def read_all_cases(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            p = line.split()
            if len(p) < 7 or line.lstrip().startswith("#"):
                continue
            rows.append({"material": p[0], "thick": p[1], "r_nm": int(p[2]),
                         "case": int(p[3]), "strain": p[4],
                         "dE": float(p[5]), "V": float(p[6])})
    if not rows:
        raise SystemExit("No data rows read from %r" % path)
    return rows


def zero_intercept_slope(V, dE):
    V = np.asarray(V, float)
    dE = np.asarray(dE, float)
    a = np.sum(V * dE) / np.sum(V * V)
    r2 = 1.0 - np.sum((dE - a * V) ** 2) / np.sum(dE ** 2)
    return a, r2


def main():
    src  = sys.argv[1] if len(sys.argv) > 1 else "dEel_all_cases.dat"
    stem = sys.argv[2] if len(sys.argv) > 2 else "figS4_parity"

    rows = read_all_cases(src)
    groups = OrderedDict()
    for r in rows:
        groups.setdefault((r["material"], r["thick"], r["strain"]), []).append(r)

    fig, ax = plt.subplots(figsize=FS.FIGSIZE_SQ)

    r2_all, xs, ys = [], [], []
    for key, (colour, _lab, msize, zo, is_open) in CFG_STYLE.items():
        for strain, marker in STRAIN_MARKER.items():
            grp = groups.get((key[0], key[1], strain))
            if not grp:
                continue
            V  = np.array([g["V"] for g in grp])
            dE = np.array([g["dE"] for g in grp])
            a, r2 = zero_intercept_slope(V, dE)
            r2_all.append(r2)

            x, y = dE, a * V
            xs.extend(x); ys.extend(y)

            if is_open:
                ax.plot(x, y, ls="none", marker=marker, ms=msize,
                        mfc="none", mec=colour, mew=1.1, zorder=zo)
            else:
                ax.plot(x, y, ls="none", marker=marker, ms=msize,
                        mfc=colour, mec=INK, mew=0.5, zorder=zo)

    lo = 0.65 * min(min(xs), min(ys))
    hi = 1.55 * max(max(xs), max(ys))
    ax.plot([lo, hi], [lo, hi], ls=(0, (5, 3)), lw=0.9, color=GREY, zorder=2)
    ax.text(0.885, 0.925, "1:1", transform=ax.transAxes, ha="center",
            va="center", color=GREY,
            rotation=45, rotation_mode="anchor")

    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(lo, hi);  ax.set_ylim(lo, hi)
    ax.set_aspect("equal", adjustable="box")

    ax.set_xlabel(r"Computed  $\Delta E_{\mathrm{el}}$  (J)", labelpad=6)
    ax.set_ylabel(r"Fitted  $\Delta E_{\mathrm{el}}$  (J)", labelpad=6)

    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_locator(LogLocator(base=10.0))
        axis.set_minor_locator(
            LogLocator(base=10.0, subs=tuple(np.arange(2, 10) * 0.1)))
        axis.set_minor_formatter(NullFormatter())

    ax.text(0.035, 0.965, r"$R^{2} > %.3f$" % (np.floor(min(r2_all) * 1e3) / 1e3),
            transform=ax.transAxes, ha="left", va="top",
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=INK, lw=1.0))

    cfg_handles = []
    for key in LEGEND_ORDER:
        colour, lab, msize, _zo, is_open = CFG_STYLE[key]
        if is_open:
            cfg_handles.append(Line2D([], [], ls="none", marker="o", ms=6.0,
                                      mfc="none", mec=colour, mew=1.1, label=lab))
        else:
            cfg_handles.append(Line2D([], [], ls="none", marker="o",
                                      ms=min(msize, 5.6), mfc=colour,
                                      mec=INK, mew=0.5, label=lab))
    strain_handles = [
        Line2D([], [], ls="none", marker=m, ms=5.6, mfc="white", mec=INK,
               mew=0.7, label=r"$\varepsilon$ = %s" % s)
        for s, m in STRAIN_MARKER.items()]

    leg1 = ax.legend(handles=cfg_handles, loc="lower right",
                     bbox_to_anchor=(0.99, 0.015),
                     frameon=False)
    leg1.get_frame().set_visible(False)
    ax.add_artist(leg1)
    leg2 = ax.legend(handles=strain_handles, loc="upper left",
                     bbox_to_anchor=(0.035, 0.875),
                     frameon=False)
    leg2.get_frame().set_visible(False)

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig("%s.%s" % (stem, ext),
                    bbox_inches="tight", facecolor="white")
    plt.close(fig)

    print("groups fitted : %d" % len(r2_all))
    print("points plotted: %d" % len(xs))
    print("min R2        : %.5f" % min(r2_all))
    print("wrote         : %s.eps/.pdf/.png" % stem)


if __name__ == "__main__":
    main()
