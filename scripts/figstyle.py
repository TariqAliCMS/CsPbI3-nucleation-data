import matplotlib as mpl

REF_W = 7.2
FIGSIZE = (REF_W, 5.4)
FIGSIZE_SQ = (REF_W, 6.8)
FIGSIZE_WIDE = (2 * REF_W, 5.2)


def use():
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica", "sans-serif"],
        "mathtext.fontset": "dejavusans",
        "font.weight": "bold",
        "font.size": 14,
        "axes.labelweight": "bold",
        "axes.titleweight": "bold",
        "axes.labelsize": 15,
        "legend.fontsize": 13,
        "xtick.labelsize": 13, "ytick.labelsize": 13,

        "xtick.direction": "in", "ytick.direction": "in",
        "xtick.top": True, "ytick.right": True,
        "xtick.major.size": 6.0, "ytick.major.size": 6.0,
        "xtick.major.width": 1.5, "ytick.major.width": 1.5,
        "xtick.minor.size": 3.5, "ytick.minor.size": 3.5,
        "xtick.minor.width": 0.9, "ytick.minor.width": 0.9,

        "axes.linewidth": 1.6,
        "lines.linewidth": 3.5,
        "legend.frameon": False,
        "axes.grid": False,

        "figure.figsize": FIGSIZE,
        "savefig.dpi": 300, "figure.dpi": 120,
        "savefig.bbox": "tight", "savefig.pad_inches": 0.03,
        "ps.fonttype": 42, "pdf.fonttype": 42,
    })
