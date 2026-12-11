#!/usr/bin/env python3

import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import palette as PAL

RESULTS = "dEel_method3_results.dat"
PARAMS  = "../data/parameters.in"

R_REF_NM = 2.4
R_MIN_NM = 2.0
R_MIN_SENS = [1.0, 2.0, 3.0]
XMAX     = 2.0
YMAX_R   = 12.5
YMAX_G   = 160.0

C_INT  = PAL.INTERIOR
C_SURF = PAL.SURFACE
C_CRIT = PAL.CRIT
C_REF  = "#e67e00"
C_KINLINE = "#1f6fb2"
EXP_LO, EXP_HI = 0.85, 1.15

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
        q = s.replace("*", "").split()
        rows.append(dict(material=q[0], thick=q[1], case=int(q[2]),
                         strain=q[3], a_MJ=float(q[5])))
    return rows


def linfit_SI(rows, material):
    pts = sorted((float(r["strain"].rstrip("%")), r["a_MJ"] * 1e6)
                 for r in rows if r["material"] == material)
    x = np.array([p[0] for p in pts]); y = np.array([p[1] for p in pts])
    B, A = np.polyfit(x, y, 1)
    return A, B


def make_funcs(P):
    g, dg, kB = P["gamma"], P["dg_chem"], P["kB"]
    def dg_net(A, B, eps):
        return np.clip(dg - (A + B * eps), 1e3, None)
    def Rstar_nm(A, B, eps):
        return 2 * g / dg_net(A, B, eps) * 1e9
    def ratio(A, B, eps, T):
        return 16 * np.pi * g**3 / (3 * dg_net(A, B, eps)**2) / (kB * T)
    return dg_net, Rstar_nm, ratio


def find_epsc(ratio, A, B, T, crit, grid):
    r = ratio(A, B, grid, T)
    idx = np.where(r >= crit)[0]
    return float(grid[idx[0]]) if len(idx) else None


def epsc_size(A, B, P, R_min_nm):
    g, dg = P["gamma"], P["dg_chem"]
    dg_need = 2 * g / (R_min_nm * 1e-9)
    e = (dg - A - dg_need) / B
    return e if 0.0 <= e <= 2.0 else None


def main():
    P = load_params(PARAMS)
    rows = load_results(RESULTS)
    crit = P["crit"]; T1 = P["T_high"]; T2 = P["T_low"]
    A_int, B_int = linfit_SI(rows, "Interior")
    A_sur, B_sur = linfit_SI(rows, "Surface")
    dg_net, Rstar_nm, ratio = make_funcs(P)

    grid = np.linspace(0, XMAX, 20000)
    ec = {
        ("int", T1): find_epsc(ratio, A_int, B_int, T1, crit, grid),
        ("int", T2): find_epsc(ratio, A_int, B_int, T2, crit, grid),
        ("sur", T1): find_epsc(ratio, A_sur, B_sur, T1, crit, grid),
        ("sur", T2): find_epsc(ratio, A_sur, B_sur, T2, crit, grid),
    }
    print("Method 3 kinetic eps_c (%):")
    for k, v in ec.items():
        print(f"  {k[0]} {k[1]:.0f} K : {v:.3f}")

    eps = np.linspace(0, XMAX, 4000)

    figa, ax = plt.subplots(figsize=(7.2, 5.4))
    ax.plot(eps, Rstar_nm(A_int, B_int, eps), color=C_INT, lw=3.5,
            label="Interior")
    ax.plot(eps, Rstar_nm(A_sur, B_sur, eps), color=C_SURF, lw=3.5,
            label="Near-surface")
    ax.axhline(R_REF_NM, color=C_REF, lw=2.6, ls="--")
    ax.text(1.55, R_REF_NM + 0.22, f"R = {R_REF_NM:.1f} nm", color=C_REF,
            fontsize=13, fontweight="bold", va="bottom", ha="left")

    for (mat, T), color in [(("int", T1), C_INT), (("sur", T1), C_SURF)]:
        e = ec[(mat, T)]
        if e is None:
            continue
        ax.plot([e, e], [0, R_REF_NM], color=color, lw=2.2, ls=":", zorder=2)
        ax.scatter([e], [R_REF_NM], color=color, s=90, zorder=7,
                   edgecolors="white", lw=1.2)
        ax.annotate(f"{e:.2f}%", xy=(e, R_REF_NM), xytext=(e, R_REF_NM + 2.3),
                    color=color, fontsize=13, fontweight="bold", ha="center",
                    arrowprops=dict(arrowstyle="->", color=color, lw=1.3))

    ax.set_xlabel(r"Clamping strain  $\varepsilon$ (%)", fontsize=15,
                  fontweight="bold")
    ax.set_ylabel(r"Critical nucleus radius  $R^{*}$ (nm)", fontsize=15,
                  fontweight="bold")
    ax.set_xlim(0, XMAX); ax.set_ylim(0, YMAX_R)
    ax.legend(loc="upper right", fontsize=13, frameon=False)
    ax.grid(False)
    figa.tight_layout()
    figa.savefig("Figure_5b.png", bbox_inches="tight", facecolor="white")
    figa.savefig("Figure_5b.pdf", bbox_inches="tight", facecolor="white")

    figb, ax = plt.subplots(figsize=(7.2, 5.4))
    ax.add_patch(plt.Rectangle((EXP_LO, 0), EXP_HI - EXP_LO, crit,
                               facecolor="#9ebdb5", edgecolor="none",
                               zorder=0))
    RMAX = 800
    ax.plot(eps, np.minimum(ratio(A_int, B_int, eps, T1), RMAX), color=C_INT,
            lw=3.5, ls="-",  label="Interior")
    ax.plot(eps, np.minimum(ratio(A_sur, B_sur, eps, T1), RMAX), color=C_SURF,
            lw=3.5, ls="-",  label="Near-surface")

    ax.axhline(crit, color=C_CRIT, lw=3.5, ls=":", zorder=3,
               label=r'$\left(\Delta G^*/k_\mathrm{B}T\right)_{\mathrm{c}} \approx 80$')

    for (mat, T), color in [(("int", T1), C_INT), (("sur", T1), C_SURF)]:
        e = ec[(mat, T)]
        ax.scatter([e], [crit], color=color, s=90, zorder=7,
                   edgecolors="white", lw=1.2)
        ax.plot([e, e], [0, crit], color=color, lw=2.2, ls="--", zorder=2)
        dx = 0.14 if mat == "int" else 0.22
        ax.annotate(f"{e:.2f}%",
                    xy=(e, crit), xytext=(e + dx, crit + 0.19 * YMAX_G),
                    color=color, fontsize=13, fontweight="bold", ha="left",
                    bbox=dict(boxstyle="round,pad=0.22", facecolor="white",
                              edgecolor=color, linewidth=1.2),
                    arrowprops=dict(arrowstyle="->", color=color, lw=1.3))

    ax.set_xlabel(r"Clamping strain  $\varepsilon$ (%)", fontsize=15,
                  fontweight="bold")
    ax.set_ylabel(r"$\Delta G^{*}\,/\,(k_{\mathrm{B}}T)$", fontsize=15,
                  fontweight="bold")
    ax.set_xlim(0, XMAX); ax.set_ylim(0, YMAX_G)
    _h, _l = ax.get_legend_handles_labels()
    ax.legend(handles=[Patch(facecolor="#9ebdb5", edgecolor="none")] + _h,
              labels=[r"Reported $\varepsilon \approx 1\%$"] + _l,
              loc="upper right", fontsize=13, frameon=False)
    ax.grid(False)
    figb.tight_layout()
    figb.savefig("Figure_5a.png", bbox_inches="tight", facecolor="white")
    figb.savefig("Figure_5a.pdf", bbox_inches="tight", facecolor="white")

    from matplotlib.lines import Line2D
    SI_TEMPS = [
        (298.15, "25°C"),
        (318.15, "45°C"),
        (333.15, "60°C"),
        (348.15, "75°C"),
        (373.15, "100°C"),
    ]
    n_si = len(SI_TEMPS)
    ec_si = {}
    LINESTYLES = ["-", "--", "-.", ":", (0, (3, 1, 1, 1, 1, 1)), (0, (5, 1))]

    figsi, ax = plt.subplots(figsize=(8.6, 6.2))
    for i, (Ti, lab) in enumerate(SI_TEMPS):
        ls = LINESTYLES[i % len(LINESTYLES)]
        ax.plot(eps, np.minimum(ratio(A_int, B_int, eps, Ti), RMAX), color=C_INT, lw=3.5, ls=ls, zorder=3)
        ax.plot(eps, np.minimum(ratio(A_sur, B_sur, eps, Ti), RMAX), color=C_SURF, lw=3.5, ls=ls, zorder=3)
        e_int = find_epsc(ratio, A_int, B_int, Ti, crit, grid)
        e_sur = find_epsc(ratio, A_sur, B_sur, Ti, crit, grid)
        ec_si[("int", Ti)] = e_int
        ec_si[("sur", Ti)] = e_sur
        if e_int is not None:
            ax.scatter([e_int], [crit], color=C_INT, s=90, zorder=8, edgecolors="white", lw=1.2)
        if e_sur is not None:
            ax.scatter([e_sur], [crit], color=C_SURF, s=90, zorder=8, edgecolors="white", lw=1.2)

    ax.axhline(crit, color=C_CRIT, lw=2.8, ls="--", zorder=3)
    ax.text(1.98, crit + 10, r"$\left(\Delta G^*/k_\mathrm{B}T\right)_{\mathrm{c}} \approx 80$",
            color=C_CRIT, fontsize=13, fontweight="bold", ha="right")

    ax.set_xlabel(r"Clamping strain  $\varepsilon$ (%)", fontsize=15, fontweight="bold")
    ax.set_ylabel(r"$\Delta G^{*}\,/\,(k_BT)$", fontsize=15, fontweight="bold")
    ax.set_xlim(0, XMAX); ax.set_ylim(0, YMAX_G)
    ax.grid(False)

    style_handles = [
        Line2D([0], [0], color="0.25", lw=3.5, ls=LINESTYLES[i], label=lab)
        for i, (Ti, lab) in enumerate(SI_TEMPS)
    ]
    ax.legend(handles=style_handles, loc="upper right",
              fontsize=13, frameon=False, title="Temperature", title_fontsize=13)

    e_int_lo = ec_si[("int", SI_TEMPS[0][0])]
    e_int_hi = ec_si[("int", SI_TEMPS[-1][0])]
    e_sur_lo = ec_si[("sur", SI_TEMPS[0][0])]
    e_sur_hi = ec_si[("sur", SI_TEMPS[-1][0])]

    ARROW = dict(arrowstyle="->", lw=1.3)

    ax.annotate(f"Interior\n{e_int_lo:.2f}%", xy=(e_int_lo, crit + 3),
                xytext=(e_int_lo - 0.03, crit + 130),
                fontsize=13, color=C_INT, fontweight="bold", ha="right",
                arrowprops=dict(color=C_INT, **ARROW))
    ax.annotate(f"{e_int_hi:.2f}%", xy=(e_int_hi, crit + 3),
                xytext=(e_int_hi + 0.15, crit + 60),
                fontsize=13, color=C_INT, fontweight="bold", ha="left",
                arrowprops=dict(color=C_INT, **ARROW))
    ax.annotate(f"Surface\n{e_sur_lo:.2f}%", xy=(e_sur_lo, crit + 3),
                xytext=(e_sur_lo - 0.03, crit + 130),
                fontsize=13, color=C_SURF, fontweight="bold", ha="right",
                arrowprops=dict(color=C_SURF, **ARROW))
    ax.annotate(f"{e_sur_hi:.2f}%", xy=(e_sur_hi, crit + 3),
                xytext=(e_sur_hi + 0.15, crit + 60),
                fontsize=13, color=C_SURF, fontweight="bold", ha="left",
                arrowprops=dict(color=C_SURF, **ARROW))

    figsi.tight_layout()
    figsi.savefig("Figure_6.png", bbox_inches="tight", facecolor="white")
    figsi.savefig("Figure_6.pdf", bbox_inches="tight", facecolor="white")

    ec_int_thermo_pct = (P["dg_chem"] / 1e6 - A_int / 1e6) / (B_int / 1e6)
    R0_int = Rstar_nm(A_int, B_int, 0.0)

    Rmin_styles = [(1.0, "#f59e0b", "-."), (2.0, "#16a34a", "--"),
                   (3.0, "#7c3aed", ":")]

    ec_int_kin_pct = find_epsc(ratio, A_int, B_int, T1, crit,
                               np.linspace(0, ec_int_thermo_pct, 20000))

    figd, ax = plt.subplots(figsize=(8.0, 5.6))
    epsd = np.linspace(0, ec_int_thermo_pct * 0.997, 6000)
    ax.plot(epsd, Rstar_nm(A_int, B_int, epsd), color=PAL.INTERIOR, lw=3.5,
            label=r"$R^{*}(\varepsilon)$ — interior", zorder=4)

    if ec_int_kin_pct is not None:
        ax.axvline(ec_int_kin_pct, color=C_KINLINE, lw=2.4, ls=(0, (5, 2)),
                   zorder=3,
                   label=rf"$\varepsilon_c^{{\mathrm{{kin}}}}$ = {ec_int_kin_pct:.3f}%")

    for Rm, col, ls in Rmin_styles:
        ax.axhline(Rm, color=col, lw=2.6, ls=ls,
                   label=rf"$R_\mathrm{{min}}$ = {Rm:.0f} nm", zorder=2)
        e = epsc_size(A_int, B_int, P, Rm)
        if e is not None:
            ax.scatter([e], [Rm], color=col, s=80, zorder=6,
                       edgecolors="white", linewidths=1.0)
            ax.plot([e, e], [0, Rm], color=col, lw=1.6, ls=ls, zorder=2)
            dx, dy = {1.0: (0.02, 6), 2.0: (0.03, 11),
                      3.0: (0.04, 17)}.get(Rm, (0.03, 11))
            ax.annotate(rf"$\varepsilon_c$ = {e:.3f}%" + "\n(size-based)",
                        xy=(e, Rm), xytext=(e + dx, Rm + dy),
                        fontsize=13, color=col, fontweight="bold", ha="left",
                        arrowprops=dict(arrowstyle="->", color=col, lw=1.0))
        else:
            ax.annotate(rf"$R_\mathrm{{min}}$={Rm:.0f} nm: no crossing"
                        + f"\n($R^{{*}}(0)$={R0_int:.2f} nm > {Rm:.0f} nm)",
                        xy=(0.02, Rm), xytext=(0.35, 26),
                        fontsize=13, color=col, fontweight="bold", ha="left",
                        arrowprops=dict(arrowstyle="->", color=col, lw=0.9))

    ax.axvline(ec_int_thermo_pct, color=PAL.CRIT, lw=2.6, ls="-.",
               label=rf"$\varepsilon_c^{{\mathrm{{th}}}}$ = {ec_int_thermo_pct:.2f}%",
               zorder=3)
    ax.annotate(r"$\varepsilon_c^{\mathrm{th}}$" + f"\n= {ec_int_thermo_pct:.2f}%",
                xy=(ec_int_thermo_pct, 38), xytext=(ec_int_thermo_pct - 0.20, 40),
                fontsize=13, color=PAL.CRIT, fontweight="bold",
                arrowprops=dict(arrowstyle="->", color=PAL.CRIT, lw=1.2))

    ax.scatter([0], [R0_int], color=PAL.INTERIOR, s=55, zorder=6)
    ax.annotate(rf"$R^{{*}}(0)$ = {R0_int:.2f} nm", xy=(0, R0_int),
                xytext=(0.03, R0_int + 7), fontsize=13, color=PAL.INTERIOR,
                fontweight="bold",
                arrowprops=dict(arrowstyle="->", color=PAL.INTERIOR, lw=0.9))

    ax.set_xlabel(r"Clamping strain  $\varepsilon$ (%)", fontsize=15)
    ax.set_ylabel(r"Critical nucleus radius  $R^{*}$ (nm)", fontsize=15)
    ax.set_xlim(-0.02, ec_int_thermo_pct + 0.06)
    ax.set_ylim(0, 50)
    ax.legend(loc="upper left", fontsize=13, frameon=False)
    ax.grid(False)
    figd.savefig("fig4d.png", bbox_inches="tight", facecolor="white")
    figd.savefig("fig4d.pdf", bbox_inches="tight", facecolor="white")

    print("Wrote Figure_5a.png/.eps, Figure_5b.png/.eps, Figure_6.png/.eps, fig4d.png/.eps")


if __name__ == "__main__":
    main()
