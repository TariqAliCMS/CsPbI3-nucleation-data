#!/usr/bin/env python3
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt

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

def linfit_MJ(rows, material):
    pts = sorted((float(r["strain"].rstrip("%")), r["a_MJ"])
                 for r in rows if r["material"] == material)
    x = np.array([p[0] for p in pts]); y = np.array([p[1] for p in pts])
    B, A = np.polyfit(x, y, 1)
    return A, B

P = load_params(PARAMS)
rows = load_results(RESULTS)
gamma = P["gamma"]
dg_chem = P["dg_chem"]
eV = 1.602176634e-19

Ai, Bi = linfit_MJ(rows, "Interior")
As, Bs = linfit_MJ(rows, "Surface")
ec_int = (dg_chem / 1e6 - Ai) / Bi
ec_sur = (dg_chem / 1e6 - As) / Bs

def dGstar_eV(eps, A, B):
    dEV = (A + B * eps) * 1e6
    dg_eff = dg_chem - dEV
    dg_eff = np.where(dg_eff <= 0, np.nan, dg_eff)
    dG = 16.0 * np.pi * gamma**3 / (3.0 * dg_eff**2)
    return dG / eV

eps = np.linspace(0.0, 2.0, 2000)
fig, ax = plt.subplots(figsize=(7.4, 5.6))
ax.plot(eps, dGstar_eV(eps, Ai, Bi), color=PAL.INTERIOR, lw=3.5,
        label="Interior nucleation", zorder=5)
ax.plot(eps, dGstar_eV(eps, As, Bs), color=PAL.SURFACE, lw=3.5,
        label="Surface nucleation", zorder=5)
ax.axvline(ec_int, color="0.35", lw=1.8, ls=":", zorder=3)
ax.axvline(ec_sur, color=PAL.SURFACE, lw=1.8, ls=":", zorder=3)

ax.set_xlabel("Clamping strain (%)", fontsize=15)
ax.set_ylabel(r"Nucleation barrier  $\Delta G^{*}$ (eV)", fontsize=15)
ax.set_yscale("log")
ax.set_xlim(0, 2.0); ax.set_ylim(1e-1, 1e6)

dG_c_eV = P["crit"] * P["kB"] * P["T_high"] / eV
q = np.sqrt(16.0 * np.pi * gamma**3 / (3.0 * P["kB"] * P["T_high"] * P["crit"]))
ax.axhline(dG_c_eV, color=PAL.CRIT, lw=2.4, ls="--", zorder=4)
ax.text(1.97, dG_c_eV * 1.5,
        rf"$\Delta G^{{*}}/k_\mathrm{{B}}T$ = {P['crit']:g}",
        color=PAL.CRIT, fontsize=12, ha="right", va="bottom", zorder=5)
for A_, B_, col in ((Ai, Bi, PAL.INTERIOR), (As, Bs, PAL.SURFACE)):
    e_kin = (dg_chem / 1e6 - A_ - q / 1e6) / B_
    if 0.0 <= e_kin <= 2.0:
        ax.scatter([e_kin], [dG_c_eV], color=col, s=90, zorder=6,
                   edgecolors="white", linewidths=1.2)
        ax.annotate(f"{e_kin:.2f}%", xy=(e_kin, dG_c_eV),
                    xytext=(e_kin + 0.10, dG_c_eV * 12),
                    color=col, fontsize=12, fontweight="bold", ha="left",
                    arrowprops=dict(arrowstyle="->", color=col, lw=1.2))
leg = ax.legend(fontsize=13, frameon=False, loc="upper left")
leg.get_frame().set_visible(False)

fig.savefig("figs4.png", bbox_inches="tight", facecolor="white")
fig.savefig("figs4.pdf", bbox_inches="tight", facecolor="white")
print(f"Wrote figs4.png/.eps   eps_c(interior)={ec_int:.3f}%  "
      f"eps_c(surface)={ec_sur:.3f}%")
