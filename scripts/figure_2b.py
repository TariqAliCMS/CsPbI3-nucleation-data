#!/usr/bin/env python3

import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import palette as PAL

import figstyle as FS
FS.use()
DATA_PATH = 'dEel_method3_results.dat'
OUT_PATH  = 'Figure_1b'

def load_results(path):
    rows = []
    for line in open(path):
        s = line.strip()
        if not s or s.startswith('#'):
            continue
        q = s.replace('*', '').split()
        rows.append(dict(material=q[0], strain=q[3], a_MJ=float(q[5])))
    return rows

def linfit(rows, material):
    pts = sorted(
        (float(r['strain'].rstrip('%')), r['a_MJ'] * 1e6)
        for r in rows if r['material'] == material
    )
    x = np.array([p[0] for p in pts])
    y = np.array([p[1] for p in pts])
    B, A = np.polyfit(x, y, 1)
    return A, B

rows         = load_results(DATA_PATH)
INT_A, INT_B = linfit(rows, 'Interior')
SUR_A, SUR_B = linfit(rows, 'Surface')

def _load_params(path="../data/parameters.in"):
    p = {}
    for line in open(path):
        s = line.split("#", 1)[0].strip()
        if "=" in s:
            k, v = s.split("=", 1)
            try:
                p[k.strip()] = float(v.strip())
            except ValueError:
                pass
    return p

_P = _load_params()
gamma   = _P["gamma"]
dg_chem = _P["dg_chem"]
kB      = _P["kB"]
T       = _P["T_high"]
crit    = _P["crit"]

GAMMA_RANGE = (0.009, 0.014)
CRIT_RANGE  = (70.0, 90.0)

eps_int_th = (dg_chem - INT_A) / INT_B
eps_sur_th = (dg_chem - SUR_A) / SUR_B


def eps_kin_of(A, B, gam, cr):
    dg_net = np.sqrt(16 * np.pi * gam ** 3 / (3 * cr * kB * T))
    return (dg_chem - A - dg_net) / B


def eps_kin_band(A, B):
    corners = [eps_kin_of(A, B, g, c)
               for g in GAMMA_RANGE for c in CRIT_RANGE]
    return min(corners), max(corners)


int_lo, int_hi = eps_kin_band(INT_A, INT_B)
sur_lo, sur_hi = eps_kin_band(SUR_A, SUR_B)

EPS_REPORTED = 1.0

XMAX = eps_sur_th + 0.08
eps  = np.linspace(0, XMAX, 8000)

def dg_net(A, B, e):
    return np.clip(dg_chem - (A + B * e), 1e3, None)

def ratio(A, B, e):
    return 16 * np.pi * gamma**3 / (3 * dg_net(A, B, e)**2) / (kB * T)

rat_int = ratio(INT_A, INT_B, eps)
rat_sur = ratio(SUR_A, SUR_B, eps)

eps_int_kin = eps_kin_of(INT_A, INT_B, gamma, crit)
eps_sur_kin = eps_kin_of(SUR_A, SUR_B, gamma, crit)

print(f"gamma = {gamma*1e3:g} mJ/m^2   cutoff = {crit:g}   "
      f"dg_chem = {dg_chem:.3g} J/m^3")
print(f"Interior:      eps_c^kin = {eps_int_kin:.3f}%  "
      f"[{int_lo:.3f} - {int_hi:.3f}]   eps_c^th = {eps_int_th:.3f}%")
print(f"Near-surface:  eps_c^kin = {eps_sur_kin:.3f}%  "
      f"[{sur_lo:.3f} - {sur_hi:.3f}]   eps_c^th = {eps_sur_th:.3f}%")
print(f"Reported {EPS_REPORTED:g}% is "
      f"{'ABOVE' if EPS_REPORTED > int_hi else 'inside'} the whole interior "
      f"range and "
      f"{'INSIDE' if sur_lo <= EPS_REPORTED <= sur_hi else 'outside'} "
      f"the near-surface range.")

YMAX   = 500000
YMIN   = 1
C_INT  = PAL.INTERIOR
C_SURF = PAL.SURFACE
C_CRIT = PAL.CRIT
C_IBAND = '#d7dae0'
C_SBAND = '#dbeafe'
C_CBAND = '#fbd5d5'
C_REP   = '#0f766e'

fig, ax = plt.subplots(figsize=(7.2, 5.4))

ax.axvspan(int_lo, int_hi, color=C_IBAND, zorder=0)
ax.axvspan(sur_lo, sur_hi, color=C_SBAND, zorder=0)

ax.text(0.035, 10 ** (0.95 * np.log10(YMAX)),
        'shaded: sensitivity range\n'
        r'($\gamma_{\gamma\delta}$ = 9-14 mJ m$^{-2}$, cutoff 70-90)' '\n'
        'grey: interior,  blue: near-surface',
        ha='left', va='top', fontsize=10, fontweight='bold',
        color='#44474d', style='italic', linespacing=1.3, zorder=9)

rat_int_c = np.where(eps < eps_int_th, rat_int, np.nan)
rat_int_c = np.where(rat_int_c <= YMAX, rat_int_c, np.nan)
rat_sur_c = np.where(eps < eps_sur_th, rat_sur, np.nan)
rat_sur_c = np.where(rat_sur_c <= YMAX, rat_sur_c, np.nan)
ax.plot(eps, rat_int_c, color=C_INT,  lw=3.5, zorder=4)
ax.plot(eps, rat_sur_c, color=C_SURF, lw=3.5, zorder=4)

ax.axhspan(CRIT_RANGE[0], CRIT_RANGE[1], color=C_CBAND, zorder=1)
ax.axhline(crit, color=C_CRIT, lw=2.8, ls='--', zorder=3)

ax.axvline(eps_int_th, color=C_INT,  lw=2.0, ls='-.', zorder=2)
ax.axvline(eps_sur_th, color=C_SURF, lw=2.0, ls='-.', zorder=2)

ax.plot([eps_int_kin]*2, [YMIN, crit], color=C_INT,  lw=1.6, zorder=5)
ax.plot([eps_sur_kin]*2, [YMIN, crit], color=C_SURF, lw=1.6, zorder=5)

ax.axvline(EPS_REPORTED, color=C_REP, lw=2.2, ls=(0, (6, 3)), zorder=6)
ax.text(EPS_REPORTED + 0.022, 10 ** (0.58 * np.log10(YMAX)),
        r'reported $\approx$ 1 %', rotation=90, ha='left', va='bottom',
        fontsize=11, fontweight='bold', color=C_REP, zorder=9)

ax.scatter([eps_int_kin], [crit], color=C_INT,  s=55, zorder=8,
           edgecolors='white', linewidths=0.8)
ax.scatter([eps_sur_kin], [crit], color='white', s=55, zorder=8,
           edgecolors=C_SURF, linewidths=0.8)

ax.set_xlim(0, XMAX)
ax.set_ylim(YMIN, YMAX)
ax.set_yscale('log')

major_vals   = [v for v in (0.0, 0.5, 1.0, 1.5) if v <= XMAX]
major_labels = [f'{v:g}%' for v in major_vals]
ax.set_xticks(major_vals)
ax.set_xticklabels(major_labels)
ax.tick_params(axis='x', which='major', pad=4)
ax.set_xlim(0, XMAX)


ax.set_yticks([1, 10, 100, 1000, 10000, 100000])
ax.set_yticklabels(['10$^0$', '10$^1$', '10$^2$', '10$^3$', '10$^4$', '10$^5$'])
ax.tick_params(axis='y', which='major')


ax.set_xlabel('Clamping strain (%)', fontsize=15, fontweight='bold',
              labelpad=24)
ax.set_ylabel(r'Nucleation barrier  $\Delta G^*/k_\mathrm{B}T$  →',
              fontsize=15, fontweight='bold', labelpad=6)

xax_tr = ax.get_xaxis_transform()
YLAB   = -0.07
YLAB2  = -0.155
SHIFT  = 0.030

ax.text(eps_int_kin, YLAB,
        r'$\varepsilon_c^{\mathrm{kin}}$',
        transform=xax_tr, ha='center', va='top',
        fontsize=13, fontweight='bold', color=C_INT, clip_on=False)

ax.text(eps_int_th - SHIFT, YLAB,
        r'$\varepsilon_c^{\mathrm{th}}$',
        transform=xax_tr, ha='center', va='top',
        fontsize=13, fontweight='bold', color=C_INT, clip_on=False)

ax.text(eps_sur_kin + SHIFT, YLAB,
        r'$\varepsilon_c^{\mathrm{kin}}$',
        transform=xax_tr, ha='center', va='top',
        fontsize=13, fontweight='bold', color=C_SURF, clip_on=False)

ax.text(eps_sur_th, YLAB,
        r'$\varepsilon_c^{\mathrm{th}}$',
        transform=xax_tr, ha='center', va='top',
        fontsize=13, fontweight='bold', color=C_SURF, clip_on=False)

legend_handles = [
    Line2D([0],[0], color=C_INT,  lw=3.5,
           label='Interior nucleation'),
    Line2D([0],[0], color=C_CRIT, lw=2.8, ls='--',
           label=r'Kinetic cutoff  ($\Delta G^*/k_\mathrm{B}T \approx 80$)'),
    Line2D([0],[0], color=C_SURF, lw=3.5,
           label='Near-surface nucleation'),
    Line2D([0],[0], color='k',    lw=2.0, ls='-.',
           label='Zero-net-driving-force limit'),
]
fig.legend(handles=legend_handles,
           bbox_to_anchor=(0.5, 0.995), loc='upper center',
           borderaxespad=0, ncol=2, frameon=False,
           handlelength=1.7, columnspacing=0.8, labelspacing=0.4,
           handletextpad=0.6,
           prop={'weight': 'bold', 'size': 13})

fig.subplots_adjust(left=0.155, right=0.975, top=0.845, bottom=0.145)
plt.savefig(OUT_PATH + '.png', dpi=300, facecolor='white')
plt.savefig(OUT_PATH + '.pdf', facecolor='white')
plt.savefig(OUT_PATH + '.pdf', facecolor='white', dpi=300)
print(f"Saved {OUT_PATH}.png / .pdf / .eps")
