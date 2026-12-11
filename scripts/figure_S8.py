#!/usr/bin/env python3
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import figstyle as FS
FS.use()
import palette as PAL

_D = {k.strip(): float(v) for k, v in (l.split("=") for l in open("../data/dsc_steele2019.in") if "=" in l)}
DH_J   = _D["dH_J_per_mol"]
T_T    = _D["T_transition_K"]
DS     = DH_J / T_T
V_M    = _D["Vm_m3_per_mol"]

T_TAB  = np.array([300, 325, 350, 375, 400], float)
OUT    = "fig_dgchem_DSC"


def dG_kJmol(T):
    return -(DH_J - T * DS) / 1000.0


def main():
    fig, ax = plt.subplots(figsize=FS.FIGSIZE)

    Tg = np.linspace(T_TAB[0] - 5, T_TAB[-1] + 5, 400)
    ax.plot(Tg, dG_kJmol(Tg), color=PAL.INTERIOR, lw=3.5, zorder=3,
            label=r"$\Delta G = -(\Delta H - T\Delta S)$")
    ax.scatter(T_TAB, dG_kJmol(T_TAB), s=90, color=PAL.INTERIOR,
               edgecolors="white", linewidths=1.2, zorder=5,
               label="tabulated values")

    for T in T_TAB:
        g = dG_kJmol(T)
        ax.annotate(f"{g:.2f}", (T, g), textcoords="offset points",
                    xytext=(0, 13), ha="center", fontsize=11,
                    fontweight="bold", color=PAL.INTERIOR)

    ax.set_xlabel(r"Temperature  $T$ (K)")
    ax.set_ylabel(r"$\Delta G = G(\delta) - G(\gamma)$   (kJ mol$^{-1}$)")
    ax.set_xlim(T_TAB[0] - 8, T_TAB[-1] + 8)
    ax.set_ylim(-7.0, -3.0)
    ax.set_xticks(T_TAB)

    def kJmol_to_1e7Jm3(g):
        return g * 1000.0 / V_M / 1e7
    axr = ax.twinx()
    axr.set_ylim(kJmol_to_1e7Jm3(-7.0), kJmol_to_1e7Jm3(-3.0))
    axr.set_ylabel(r"$\Delta G$   (10$^{7}$ J m$^{-3}$)", labelpad=8)

    ax.text(0.03, 0.06,
            rf"$\Delta H$ = {DH_J/1000:.2f} kJ mol$^{{-1}}$,  "
            rf"$T_\mathrm{{t}}$ = {T_T:.1f} K" "\n"
            rf"$\Delta S$ = $\Delta H/T_\mathrm{{t}}$ = {DS:.2f} "
            rf"J K$^{{-1}}$ mol$^{{-1}}$",
            transform=ax.transAxes, fontsize=11, color="0.30",
            ha="left", va="bottom")

    ax.legend(loc="upper left", frameon=False)
    ax.grid(False)

    for ext in ("png", "pdf"):
        fig.savefig(f"{OUT}.{ext}", bbox_inches="tight", facecolor="white")
    print(f"  dS = dH/T_t = {DS:.3f} J/K/mol")
    print(f"  {'T(K)':>5} {'kJ/mol':>9} {'meV/f.u.':>10} {'1e7 J/m3':>10}")
    for T in T_TAB:
        g = dG_kJmol(T)
        print(f"  {T:>5.0f} {g:>9.2f} {g/0.09649:>10.1f} "
              f"{g*1000/V_M/1e7:>10.2f}")
    print(f"  wrote {OUT}.png / .pdf / .eps")


if __name__ == "__main__":
    main()
