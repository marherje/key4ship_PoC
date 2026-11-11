"""Shared style of the clustering paper's figures (v3).

Only reds and blues; every algorithm also has its own marker, fill and line style, so the figures
read in black and white. NuCLUE, the algorithm the paper is about, is the dark red solid line.
"""
import matplotlib.pyplot as plt

# (label, config name in the outputs, colour, marker, filled, line style, line width)
ALGS = [
    ("Truth clustering", "truth", "#08306b", "s", False, ":", 1.0),
    ("NuCLUE", "nuclue", "#a50f15", "o", True, "-", 1.6),
    ("k4CLUE", "k4clue", "#2171b5", "^", True, "--", 1.1),
    ("CyberCluster", "cyberclustermod", "#6baed6", "v", False, "-.", 1.1),
    ("ArborMod", "arbor", "#fb6a4a", "D", False, (0, (1, 1.5)), 1.1),
]
QUIET = "#525252"


def setup():
    plt.rcParams.update({
        "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 7.5,
        "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.linewidth": 0.8,
        "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
        "savefig.bbox": "tight", "savefig.dpi": 200, "pdf.fonttype": 42,
    })


def kw(alg, line=True, ms=4.5):
    """errorbar keyword arguments for one algorithm."""
    _, _, col, mk, filled, ls, lw = alg
    return dict(color=col, marker=mk, mfc=col if filled else "white", mec=col, ms=ms,
                ls=ls if line else "none", lw=lw, capsize=1.6, elinewidth=0.8)
