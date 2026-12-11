#!/usr/bin/env python3
import re, csv, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = "."

PER_RADIUS = "dEel_all_cases.dat"

CFG_NAME = {("Interior", "bare"): "Interior",
            ("Surface", "bare"):  "Surface (no cap)"}


def read_per_radius(path=PER_RADIUS):
    rows = []
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        f = line.split()
        mat, th = f[0], f[1]
        cfg = CFG_NAME.get((mat, th), f"{mat} {th} nm")
        t = 0 if th == "bare" else int(th)
        rows.append((cfg, t, float(f[4].rstrip("%")), int(f[2]),
                     float(f[5]), float(f[6])))
    return rows


THICK_VRH = [(int(r[0]), int(r[1]), int(r[2]), float(r[3]))
             for r in (l.strip().split(",") for l in open("../data/thick_cap_energies.csv").readlines()[1:])
             if len(r) == 4]


import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import figstyle as _FS
import figstyle as FS
_FS.use()
plt.rcParams.update({"legend.frameon": False,
                     "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
                     "ps.fonttype": 42, "pdf.fonttype": 42})
import palette as PAL
K = 1.0
COL = {"Interior": "#000000", "Surface (no cap)": "#1f77b4",
       "CuSCN 3 nm": "#2ca02c", "CuSCN 36 nm": "#d62728", "CuSCN 51 nm": "#9467bd",
       "P3HT 3 nm": "#8c564b", "P3HT 36 nm": "#e377c2", "P3HT 51 nm": "#7f7f7f"}
MK = {"Interior": "o", "Surface (no cap)": "s", "CuSCN 3 nm": "^", "CuSCN 36 nm": "^",
      "CuSCN 51 nm": "^", "P3HT 3 nm": "D", "P3HT 36 nm": "D", "P3HT 51 nm": "D"}
ORDER = list(COL)

def build_data():
    out = {}
    for cfg, t, e, R, dE, V in read_per_radius():
        out.setdefault((cfg, e), []).append((R, dE, V))
    return {k: sorted(v) for k, v in out.items()}

def build_thick():
    return []

def zero_intercept_fit(V, dE):
    V, dE = np.asarray(V), np.asarray(dE)
    return (V * dE).sum() / (V ** 2).sum()

def figure_S10(data):
    fig, axes = plt.subplots(1, 3, figsize=FS.FIGSIZE_WIDE, sharey=False)
    csv_rows = [("config", "strain_pct", "R_nm", "dgel_i_Jm3", "dgel_fit_Jm3", "ratio")]
    for ax, e in zip(axes, (0, 1, 2)):
        for c in ORDER:
            pts = data[(c, e)]
            R = np.array([p[0] for p in pts]); dE = np.array([p[1] for p in pts])
            V = np.array([p[2] for p in pts])
            gi = dE / V
            gfit = zero_intercept_fit(V, dE)
            ax.plot(R, gi / gfit, marker=MK[c], color=COL[c], ms=7.0, lw=1.6,
                    label=c if e == 0 else None)
            for r, g, q in zip(R, gi, gi / gfit):
                csv_rows.append((c, e, r, f"{g:.6e}", f"{gfit:.6e}", f"{q:.5f}"))
        ax.axhline(1, color="k", lw=1.2, ls="--")
        ax.set_xlabel("$R$ (nm)")
        ax.set_title(f"clamping strain {e} %")
        ax.set_xticks([36, 45, 51, 69, 90])
    axes[0].set_ylabel(r"$\Delta g_{\mathrm{el},i}\,/\,\Delta g_{\mathrm{el}}^{\mathrm{fit}}$")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, ncol=4, loc="lower center",
               bbox_to_anchor=(0.5, -0.12), handlelength=1.5, columnspacing=1.2)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    for ext in ("pdf", "png"):
        fig.savefig(f"{OUT}/Figure_S10.{ext}", dpi=300, bbox_inches="tight")
    with open(f"{OUT}/Figure_S10_data.csv", "w", newline="") as f:
        csv.writer(f).writerows(csv_rows)
    plt.close(fig)

def figure_S11(caps, thick):
    fig, ax = plt.subplots(figsize=FS.FIGSIZE)
    colors = {0: "#1f77b4", 1: "#d62728", 2: "#2ca02c"}
    csv_rows = [("clamp_pct", "R_nm", "tcap_nm", "tcap_over_R", "dgel_Jm3", "source")]

    def series(R, clamp, tsel):
        pts = sorted((t / R, g) for t, Rr, c, g in THICK_VRH
                     if Rr == R and c == clamp and t in tsel)
        return [p[0] for p in pts], [p[1] for p in pts]

    PROD, THICK = (3, 36, 51), (108, 216, 360, 540)
    for e in (0, 1, 2):
        x, y = series(36, e, PROD)
        ax.plot(x, y, "o-", color=colors[e], ms=9.0, lw=1.8,
                label=f"{e} %, $R$ = 36 nm (original)")
        for a, b in zip(x, y):
            csv_rows.append((e, 36, round(a*36), a, f"{b:.6e}", "production"))
        x, y = series(36, e, THICK)
        ax.plot(x, y, "o--", mfc="none", color=colors[e], ms=9.0, lw=1.8,
                label=f"{e} %, $R$ = 36 nm (thick cap)")
        for a, b in zip(x, y):
            csv_rows.append((e, 36, round(a*36), a, f"{b:.6e}", "thick cap"))

    x, y = series(45, 1, (135, 270, 450, 675))
    ax.plot(x, y, "^:", color=colors[1], ms=10.0, lw=1.8,
            label="1 %, $R$ = 45 nm (thick cap)")
    for a, b in zip(x, y):
        csv_rows.append((1, 45, round(a*45), a, f"{b:.6e}", "thick cap R=45"))

    ax.set_xscale("log")
    ax.set_xlabel(r"$t_{\mathrm{cap}}/R$")
    ax.set_ylabel(r"$\Delta g_{\mathrm{el}}$ (J m$^{-3}$)")
    ax.set_xlim(0.05, 25)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2,
              frameon=False, columnspacing=1.4, handlelength=2.2)
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    for ext in ("pdf", "png"):
        fig.savefig(f"{OUT}/Figure_S11.{ext}", dpi=300, bbox_inches="tight")
    with open(f"{OUT}/Figure_S11_data.csv", "w", newline="") as f:
        csv.writer(f).writerows(csv_rows)
    plt.close(fig)


if __name__ == "__main__":
    data = build_data()
    figure_S10(data)
    figure_S11(data, build_thick())
    print("wrote Figure_S10.{pdf,eps,png}, Figure_S11.{pdf,eps,png} and data CSVs")
