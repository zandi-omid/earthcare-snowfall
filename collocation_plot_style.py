"""Shared presentation typography for the collocated-scene figures."""

import argparse
import math


def font_size(value):
    size = float(value)
    if not math.isfinite(size) or size <= 0:
        raise argparse.ArgumentTypeError("font size must be finite and positive")
    return size


def add_font_argument(parser):
    parser.add_argument("--font-size", type=font_size, default=14.0,
                        help="tick, legend, and colorbar text size in points (default: 14); axis labels are 2 points larger")


def apply_plot_fonts(size):
    import matplotlib as mpl

    mpl.rcParams.update({
        "font.size": size,
        "axes.labelsize": size + 2,
        "axes.titlesize": size + 2,
        "xtick.labelsize": size,
        "ytick.labelsize": size,
        "legend.fontsize": size,
        "figure.titlesize": size + 2,
    })
