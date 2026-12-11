#!/usr/bin/env python3
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap, Normalize
from scipy.optimize import least_squares
import figstyle as FS
FS.use()

INK = "#000000"
MARK = "#c0302b"
T_MODEL = (3, 36, 51)


def load():
    rows = [l.strip().split(",") for l in open("thresholds.csv")][1:]
    grid = [(float(r[2]), float(r[1]), float(r[11])) for r in rows if r[0].startswith("CAP_E")]
    real = {m: (float(r[2]), [float(x[11]) for x in rows if x[0] == m])
            for r in rows for m in ("P3HT", "CuSCN") if r[0] == m}
    return np.array(grid), real


def model(p, E, t):
    e0, einf, S0, n, a = p
    return einf + (e0 - einf) / (1.0 + (E ** a * t / S0) ** n)


def fit(grid):
    E, t, y = grid.T
    r = least_squares(lambda p: model(p, E, t) - y, [0.82, 0.0, 800.0, 1.0, 1.0])
    dof = len(y) - len(r.x)
    cov = np.linalg.inv(r.jac.T @ r.jac) * (r.fun ** 2).sum() / dof
    return r.x, np.sqrt(np.diag(cov)), np.sqrt((r.fun ** 2).mean()), np.abs(r.fun).max()


def main():
    grid, real = load()
    p, se, rmse, rmax = fit(grid)
    names = ("eps_0", "eps_inf", "S_0", "n", "alpha")
    with open("figure_5_fit.txt", "w") as fh:
        fh.write("eps_c_kin(E,t) = eps_inf + (eps_0 - eps_inf) / (1 + (E^alpha t / S_0)^n)\n")
        fh.write("E in GPa, t in nm, eps in %; 15 model caps\n")
        for k, v, s in zip(names, p, se):
            fh.write(f"{k:8s} {v:12.5g} +/- {s:.3g}\n")
        fh.write(f"RMSE     {rmse:.5f}\nmax|res| {rmax:.5f}\n")

    EMAX, TMAX = 132.0, 420.0
    Ee = np.linspace(0, np.sqrt(EMAX), 801) ** 2
    te = np.linspace(0, np.sqrt(TMAX), 801) ** 2
    Eg = 0.25 * (np.sqrt(Ee[:-1]) + np.sqrt(Ee[1:])) ** 2
    tg = 0.25 * (np.sqrt(te[:-1]) + np.sqrt(te[1:])) ** 2
    EE, TT = np.meshgrid(Eg, tg)
    ZZ = model(p, EE, TT)

    cmap = LinearSegmentedColormap.from_list(
        "map", [(0.0, "#2156a5"), (0.28, "#dce7f5"), (0.47, "#8fb5a6"),
                (0.68, "#f7f1f1"), (1.0, "#c0302b")])
    norm = Normalize(vmin=0.1, vmax=0.85)

    fig, ax = plt.subplots(figsize=FS.FIGSIZE)
    im = ax.pcolormesh(Ee, te, ZZ, cmap=cmap, norm=norm, shading="flat",
                       rasterized=True, zorder=0)
    ax.contour(EE, TT, ZZ, levels=[0.2, 0.4, 0.6, 0.8], colors=INK,
               linewidths=1.2, zorder=2)
    for Ei in sorted(set(grid[:, 0])):
        ax.scatter(np.full(3, Ei), T_MODEL, marker="o", s=55, facecolor="white",
                   edgecolor=INK, linewidth=1.5, zorder=4)
    ax.scatter(np.full(3, real["P3HT"][0]), T_MODEL, marker="D", s=70,
               facecolor=MARK, edgecolor=INK, linewidth=1.4, zorder=5)
    ax.scatter(np.full(3, real["CuSCN"][0]), T_MODEL, marker="v", s=75,
               facecolor=MARK, edgecolor=INK, linewidth=1.4, zorder=5)

    cb = fig.colorbar(im, ax=ax, pad=0.02, fraction=0.05)
    cb.set_label(r"Kinetic critical strain $\varepsilon_c^{\mathrm{kin}}$ (%)")
    cb.set_ticks([0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8])

    h = [Line2D([], [], color=INK, lw=1.2,
                label=r"$\varepsilon_c^{\mathrm{kin}}$ = 0.2, 0.4, 0.6, 0.8 %"),
         Line2D([], [], ls="none", marker="o", mfc="white", mec=INK, ms=8,
                label="simulated (E, t) grid"),
         Line2D([], [], ls="none", marker="D", mfc=MARK, mec=INK, ms=8, label="P3HT"),
         Line2D([], [], ls="none", marker="v", mfc=MARK, mec=INK, ms=8, label="CuSCN")]
    ax.legend(handles=h, loc="upper right", borderpad=0.4, labelspacing=0.3)
    ax.set_xscale("function", functions=(np.sqrt, np.square))
    ax.set_yscale("function", functions=(np.sqrt, np.square))
    ax.set_xlim(0, EMAX)
    ax.set_ylim(0, TMAX)
    ax.set_xticks([0, 0.5, 2, 8, 20, 32, 64, 128])
    ax.set_xticklabels(["0", "0.5", "2", "8", "20", "32", "64", "128"])
    ax.set_yticks([0, 3, 10, 25, 50, 100, 200, 400])
    ax.set_yticklabels(["0", "3", "10", "25", "50", "100", "200", "400"])
    ax.minorticks_off()
    ax.set_xlabel(r"Cap modulus $E_{\mathrm{cap}}$ (GPa)")
    ax.set_ylabel(r"Cap thickness $t_{\mathrm{cap}}$ (nm)")
    for ext in ("png", "pdf"):
        fig.savefig(f"Figure_5.{ext}", facecolor="white")
    print("Figure 5 fit:", dict(zip(names, np.round(p, 4))), "RMSE", round(rmse, 5))


if __name__ == "__main__":
    main()
