#!/usr/bin/env python3
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle, Wedge, FancyArrow
from matplotlib.offsetbox import TextArea, HPacker, VPacker, AnnotationBbox
from matplotlib.lines import Line2D

import figstyle as FS
FS.use()

C_FILM = "#ece5b7"
C_NUC  = "#05cd05"
C_NUCA = "#0a5c0a"
C_SUB  = "#a23333"
C_CAP  = "#a6a6dc"
C_VAP  = "#ffffff"
C_TEN  = "#141414"
C_REL  = "#2f6fbb"
C_STR  = "#8b0000"
C_STR2 = "#2f6fbb"
C_BULK = "#7d7d7d"
C_EDGE = "#7a7a7a"

FS_LBL, FS_SUB, FS_NOTE, FS_TAG = 15.0, 14.0, 13.0, 17.0


def arrow(ax, x, y, dx, dy, color, lw=1.6, hw=0.022, hl=0.028, z=6):
    ax.add_patch(FancyArrow(x, y, dx, dy, width=0.0025, head_width=hw,
                            head_length=hl, length_includes_head=True,
                            color=color, lw=0, zorder=z))


def bare(ax):
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")


def panel_a(ax):
    bare(ax)
    xl, xr = 0.26, 0.95

    def stack(y0, hs=0.055, hf=0.075):
        ax.add_patch(Rectangle((xl, y0), xr - xl, hs, facecolor=C_SUB,
                               edgecolor="none", zorder=2))
        ax.add_patch(Rectangle((xl, y0 + hs), xr - xl, hf, facecolor=C_FILM,
                               edgecolor=C_EDGE, lw=0.8, zorder=2))
        return y0 + hs, y0 + hs + hf

    fb, ft = stack(0.70)
    ax.text(0.5, ft + 0.045, r"$T_\mathrm{anneal}$: stress-free",
            fontsize=FS_LBL, ha="center", va="bottom")
    ax.text(xl - 0.02, fb + 0.037, "film", fontsize=FS_NOTE, ha="right",
            va="center")
    ax.text(xl - 0.02, 0.70 + 0.027, "substrate", fontsize=FS_NOTE,
            ha="right", va="center")

    arrow(ax, 0.50, 0.690, 0, -0.120, C_TEN, hw=0.026, hl=0.032)
    ax.text(0.525, 0.632, "cooling", fontsize=FS_NOTE, ha="left",
            va="center")

    fb2, ft2 = stack(0.325)
    inset = 0.18 * (xr - xl)
    ax.add_patch(Rectangle((xl + inset, fb2), (xr - xl) - 2 * inset,
                           ft2 - fb2, facecolor="none", edgecolor=C_TEN,
                           lw=1.8, ls=(0, (4, 3)), zorder=4))
    ym = 0.5 * (fb2 + ft2)
    arrow(ax, xl + inset, ym, -(inset - 0.018), 0, C_TEN)
    arrow(ax, xr - inset, ym, (inset - 0.018), 0, C_TEN)
    ax.text(0.5, ft2 + 0.030,
            r"$T_\mathrm{room}$: biaxial tension  "
            r"$\varepsilon_\|^\mathrm{clamp}$",
            fontsize=FS_LBL, ha="center", va="bottom", color=C_TEN)
    ax.text(0.5, fb2 - 0.090, "dashed: free-standing width",
            fontsize=FS_NOTE, ha="center", va="top", color="0.40")

    ax.text(0.5, 0.150,
            r"$\alpha_\gamma > \alpha_s$: thermal-contraction estimate" "\n"
            r"$\varepsilon_\|^\mathrm{clamp} \approx 1$ % (Steele et al.)",
            fontsize=FS_NOTE, ha="center", va="top", linespacing=1.5)


def panel_b(ax):
    bare(ax)
    xl, xr = 0.04, 0.96
    y_sub, y_film, y_top = 0.345, 0.445, 0.785

    ax.add_patch(Rectangle((xl, 0.0), xr - xl, y_sub, facecolor=C_VAP,
                           edgecolor="none", zorder=0))
    ax.add_patch(Rectangle((xl, y_sub), xr - xl, y_film - y_sub,
                           facecolor=C_SUB, edgecolor="none", zorder=2))
    ax.add_patch(Rectangle((xl, y_film), xr - xl, y_top - y_film,
                           facecolor=C_FILM, edgecolor=C_EDGE, lw=0.8,
                           zorder=2))

    r = 0.052
    x1, x2 = 0.30, 0.70

    ax.plot([xl, xr], [y_top + 0.003] * 2, color=C_TEN, lw=1.5,
            solid_capstyle="butt", zorder=6)
    ax.text(xl + 0.015, y_top + 0.016, "free surface", fontsize=FS_NOTE,
            ha="left", va="bottom")

    def squeeze(cx, cy, rr):
        for dx, dy in ((1, 1), (-1, 1), (1, -1), (-1, -1)):
            k = 0.70
            arrow(ax, cx + dx * rr * 0.92, cy + dy * rr * 0.92,
                  -dx * rr * k, -dy * rr * k, C_NUCA, hw=0.016, hl=0.020, z=7)

    def resist(cx, cy, rr, up=True):
        pts = [(1, 0), (-1, 0)] + ([(0, 1)] if up else []) + [(0, -1)]
        for dx, dy in pts:
            arrow(ax, cx + dx * rr * 1.18, cy + dy * rr * 1.18,
                  dx * 0.055, dy * 0.055, C_TEN, hw=0.016, hl=0.020, z=7)

    cy1 = 0.5 * (y_film + y_top)
    ax.add_patch(Circle((x1, cy1), r, facecolor=C_NUC, edgecolor="none",
                        zorder=5))
    squeeze(x1, cy1, r)
    resist(x1, cy1, r)
    ax.text(x1, y_sub - 0.045, "interior\nconstrained", fontsize=FS_NOTE,
            ha="center", va="top", linespacing=1.4)

    ax.add_patch(Wedge((x2, y_top), r, 180, 360, facecolor=C_NUC,
                       edgecolor="none", zorder=5))
    squeeze(x2, y_top - r * 0.45, r * 0.72)
    resist(x2, y_top - r * 0.55, r * 0.80, up=False)
    arrow(ax, x2, y_top + 0.012, 0, 0.085, C_REL, hw=0.020, hl=0.026, z=7)
    ax.text(x2, y_sub - 0.045, "near-surface\npartly relaxed",
            fontsize=FS_NOTE, ha="center", va="top", linespacing=1.4)

    def _t(txt, col):
        return TextArea(txt, textprops=dict(color=col, fontsize=FS_NOTE))
    key = VPacker(
        children=[_t(r"green: $\delta$ contracts  ($V_\delta < V_\gamma$)", C_NUCA),
                  HPacker(children=[_t(r"black: $\gamma$ matrix resists", C_TEN),
                                    _t("blue: free surface relaxes", C_REL)],
                          align="baseline", pad=0, sep=18)],
        align="center", pad=0, sep=7)
    ax.add_artist(AnnotationBbox(key, (0.5, 0.150), xycoords=ax.transAxes,
                                 box_alignment=(0.5, 1.0), frameon=False,
                                 pad=0, zorder=9))


def panel_c(ax):
    XG, XD = 0.28, 0.74
    WG, WD = 0.15, 0.19
    EG, ED = -1.00, -1.80
    YCUT   = -0.05
    KG = (YCUT - EG) / WG ** 2
    KD = (YCUT - ED) / WD ** 2

    LIFT = {"none": (0.000, 0.000),
            "surf": (0.110, 0.330),
            "int":  (0.260, 0.700)}

    YLO, YHI = -2.15, 1.25

    def branch(xc, k, e0, w, lift):
        we = np.sqrt(max(YCUT - (e0 + lift), 0.0) / k)
        t = np.linspace(xc - we, xc + we, 300)
        return t, e0 + lift + k * (t - xc) ** 2

    series = [("none", C_TEN,  (0, (5, 3)), 2.8, "no strain"),
              ("surf", C_STR2, "-",         3.0, "strain, near-surface"),
              ("int",  C_STR,  "-",         3.2, "strain, interior")]

    lev = {}
    for key, col, ls, lw, lab in series:
        lg, ld = LIFT[key]
        tg, yg = branch(XG, KG, EG, WG, lg)
        td, yd = branch(XD, KD, ED, WD, ld)
        ax.plot(tg, yg, color=col, ls=ls, lw=lw, zorder=4, label=lab)
        ax.plot(td, yd, color=col, ls=ls, lw=lw, zorder=4)
        lev[key] = (EG + lg, ED + ld)

    ta = np.linspace(XG + WG, XD - WD, 120)
    mid = 0.5 * (XG + WG + XD - WD)
    half = 0.5 * (XD - WD - XG - WG)
    ax.plot(ta, YCUT + 0.22 * (1.0 - ((ta - mid) / half) ** 2),
            color="0.35", ls=(0, (1.5, 2.5)), lw=2.0, zorder=3)

    for key, col, _, _, _ in series:
        eg, ed = lev[key]
        ax.plot([XG, XD], [eg, ed], ls="none", marker="o", ms=7.0,
                color=col, markeredgecolor="white", markeredgewidth=1.2,
                zorder=7)

    for key, col in (("none", C_TEN), ("surf", C_STR2), ("int", C_STR)):
        eg, ed = lev[key]
        ax.plot([0.055, 0.56], [eg] * 2, color=col, lw=1.0, ls=(0, (3, 3)),
                zorder=1)
        ax.plot([0.055, 0.92], [ed] * 2, color=col, lw=1.0, ls=(0, (3, 3)),
                zorder=1)

    def gap(xa, key, col, lab, fs=FS_NOTE):
        y_hi, y_lo = lev[key]
        ax.annotate("", xy=(xa, y_lo), xytext=(xa, y_hi),
                    arrowprops=dict(arrowstyle="<->", lw=1.6, color=col,
                                    shrinkA=0, shrinkB=0), zorder=6)
        ax.text(xa, y_lo - 0.085, lab, color=col, fontsize=fs,
                ha="center", va="top")

    gap(0.090, "none", C_TEN,  r"$|\Delta g_\mathrm{chem}|$")
    gap(0.300, "surf", C_STR2, r"$\Delta g_\mathrm{net}^\mathrm{surf}$")
    gap(0.510, "int",  C_STR,  r"$\Delta g_\mathrm{net}^\mathrm{int}$")

    ax.text(XG, YCUT + 0.12, r"$\gamma$-CsPbI$_3$", fontsize=FS_LBL,
            ha="center", va="bottom", color="0.25")
    ax.text(XD, YCUT + 0.12, r"$\delta$-CsPbI$_3$", fontsize=FS_LBL,
            ha="center", va="bottom", color="0.25")


    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(YLO, YHI)
    ax.set_xticks([])
    ax.set_yticks([])
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_linewidth(1.5)
        ax.spines[side].set_color("0.25")
    ax.set_xlabel(r"order parameter  ($\gamma \rightarrow \delta$)", labelpad=6)
    ax.set_ylabel("energy of the uniform phase", labelpad=8)
    leg = ax.legend(loc="upper left", frameon=True, handlelength=2.1,
                    labelspacing=0.45, borderpad=0.5, handletextpad=0.7,
                    borderaxespad=0.5, facecolor="white",
                    edgecolor="0.55", framealpha=1.0)
    leg.get_frame().set_linewidth(1.0)


def main():
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 5.2),
                             gridspec_kw=dict(width_ratios=[1.0, 1.18, 1.12]))
    panel_a(axes[0])
    panel_b(axes[1])
    panel_c(axes[2])
    for ax, tag in zip(axes[:2], "ab"):
        ax.text(0.0, 1.0, f"({tag})", transform=ax.transAxes, fontsize=FS_TAG,
                fontweight="bold", ha="left", va="top")
    axes[2].text(-0.095, 1.02, "(c)", transform=axes[2].transAxes,
                 fontsize=FS_TAG, fontweight="bold", ha="left", va="bottom")
    fig.subplots_adjust(left=0.012, right=0.99, top=0.93, bottom=0.10,
                        wspace=0.20)
    for ext in ("png", "pdf"):
        fig.savefig(f"Figure_1_schematic.{ext}", dpi=300, facecolor="white",
                    bbox_inches="tight")
    print("  wrote Figure_1_schematic.png / .pdf / .eps")
    plt.close(fig)


if __name__ == "__main__":
    main()
