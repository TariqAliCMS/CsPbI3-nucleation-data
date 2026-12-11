#!/usr/bin/env python3
import sys, numpy as np
import matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.lines import Line2D

INPUT   = sys.argv[1] if len(sys.argv) > 1 else "dEel_all_cases_stiffness.dat"
OUTBASE = sys.argv[2] if len(sys.argv) > 2 else "figS8_parity"
INK = "#000000"
import figstyle as FS
FS.use()
import palette as PAL


E_GPA  = {"CAP_E1": 0.5, "CAP_E2": 2, "CAP_E3": 8, "CAP_E4": 32, "CAP_E5": 128}
COLOR  = {"CAP_E1": "#dc2626", "CAP_E2": "#f59e0b", "CAP_E3": "#16a34a",
          "CAP_E4": "#2563eb", "CAP_E5": "#111827"}
MARKER = {"3": "D", "36": "v", "51": "^"}

def read_data(path):
    rows = []
    for line in open(path):
        s = line.strip()
        if not s or s.startswith("#"): continue
        p = s.split()
        if len(p) < 7 or p[0] not in E_GPA: continue
        rows.append(dict(material=p[0], thick=p[1], case=int(p[3]),
                         dE=float(p[5]), V=float(p[6])))
    return rows

def through_origin_fit(V, dE):
    V = np.asarray(V, float); dE = np.asarray(dE, float)
    a = np.sum(V*dE)/np.sum(V*V)
    r2 = 1 - np.sum((dE - a*V)**2)/np.sum(dE**2)
    return a, r2

def main():
    rows = read_data(INPUT)
    groups = {}
    for r in rows:
        groups.setdefault((r["material"], r["thick"], r["case"]), []).append(r)

    fig, ax = plt.subplots(figsize=FS.FIGSIZE_SQ)
    r2min, npts = 1.0, 0
    xs_all = []
    for (mat, th, case), g in groups.items():
        V = np.array([x["V"] for x in g]); dE = np.array([x["dE"] for x in g])
        a, r2 = through_origin_fit(V, dE)
        r2min = min(r2min, r2); npts += len(g)
        xs_all += list(dE)
        ax.scatter(dE, a*V, marker=MARKER[th], s=55, facecolor="none",
                   edgecolor=COLOR[mat], linewidth=1.5, zorder=3)
    lo, hi = min(xs_all)*0.7, max(xs_all)*1.4
    ax.plot([lo, hi], [lo, hi], ls=(0, (5, 3)), color=INK, lw=1.4, zorder=2)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    ax.set_aspect("equal")
    ax.set_xlabel(r"Computed $\Delta E_{\mathrm{el}}$ (J)")
    ax.set_ylabel(r"Fitted $\Delta E_{\mathrm{el}}$ (J)")

    h_E = [Line2D([], [], ls="none", marker="o", markerfacecolor="none",
                  markeredgecolor=COLOR[k], markeredgewidth=1.5, ms=8,
                  label=f"{E_GPA[k]:g} GPa") for k in E_GPA]
    h_t = [Line2D([], [], ls="none", marker=MARKER[t], markerfacecolor="none",
                  markeredgecolor=INK, markeredgewidth=1.5, ms=8,
                  label=f"{t} nm") for t in ("3", "36", "51")]
    leg1 = ax.legend(handles=h_E, loc="upper left", title=r"Cap modulus $E$",
                     title_fontsize=13, borderpad=0.4, labelspacing=0.3, frameon=False)
    ax.add_artist(leg1)
    ax.legend(handles=h_t, loc="lower right", title=r"Cap thickness $t$",
              title_fontsize=13, borderpad=0.4, labelspacing=0.3, frameon=False)
    ax.text(0.97, 0.35, f"{len(groups)} fits, {npts} points\n"
            rf"min $R^2$ = {r2min:.4f}", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=12)
    for ext in ("png", "pdf"):
        fig.savefig(f"{OUTBASE}.{ext}", facecolor="white")
    print(f"Wrote {OUTBASE}.png/.eps/.pdf  groups={len(groups)} points={npts} minR2={r2min:.5f}")

if __name__ == "__main__":
    main()
