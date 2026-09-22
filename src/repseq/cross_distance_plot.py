#!/usr/bin/env python3
"""Between-subject distance histogram plotting.

Port of old/bcr_plot_between_subject_distance.R plotCrossHam() function.
"""

from __future__ import annotations

from typing import Optional

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.axes import Axes


def plot_cross_ham(
    vec1: np.ndarray,
    vec2: np.ndarray,
    plot_freq: bool = True,
    bin_size: float = 0.01,
    vec_max: Optional[float] = None,
    density_x: Optional[np.ndarray] = None,
    density_y: Optional[np.ndarray] = None,
    color1: str = "royalblue",
    color2: str = "springgreen",
    transparency: float = 0.7,
    title: str = "",
    label1: str = "",
    label2: str = "",
    xlabel: str = "Hamming Distance (Normalized by Length)",
    ylabel: str = "",
    zero_line: bool = False,
    zero_line_color: str = "darkgoldenrod",
    ax: Optional[Axes] = None,
) -> Axes:
    """Mirrored histogram of within- and between-group distances.

    Upper half shows vec1 (within-group), lower half shows vec2 (between-group).

    Args:
        vec1: Within-group distance values.
        vec2: Between-group (cross) distance values.
        plot_freq: If True, plot counts; if False, plot density.
        bin_size: Histogram bin width.
        vec_max: Maximum value for x-axis.
        density_x/y: Optional density curve overlay for vec1.
        color1: Color for vec1 histogram.
        color2: Color for vec2 histogram.
        transparency: Alpha transparency.
        title: Plot title.
        label1: Text label for vec1.
        label2: Text label for vec2.
        xlabel: X-axis label.
        ylabel: Y-axis label.
        zero_line: Draw horizontal line at y=0.
        zero_line_color: Color of zero line.
        ax: Matplotlib Axes.

    Returns:
        Matplotlib Axes.
    """
    vec1 = np.asarray(vec1, dtype=float)
    vec2 = np.asarray(vec2, dtype=float)
    vec1 = vec1[~np.isnan(vec1)]
    vec2 = vec2[~np.isnan(vec2)]

    if len(vec1) == 0 and len(vec2) == 0:
        print("vec1 and vec2 contain only NAs. Nothing is plotted.")
        if ax is None:
            _, ax = plt.subplots()
        return ax

    if vec_max is None:
        vec_max = max(
            np.max(vec1) if len(vec1) > 0 else 0,
            np.max(vec2) if len(vec2) > 0 else 0,
        )

    bins = np.arange(0, vec_max + bin_size * 2, bin_size)

    if ax is None:
        _, ax = plt.subplots(figsize=(8, 5))

    # vec1: upper half
    if len(vec1) > 0:
        ax.hist(vec1, bins=bins, density=not plot_freq,
                color=color1, alpha=transparency, edgecolor="white", linewidth=0.3,
                label=label1)

    # density curve overlay
    if density_x is not None and density_y is not None and not plot_freq:
        ax.plot(density_x, density_y, color="purple", linestyle="--", linewidth=2)

    # vec2: lower half (negative)
    if len(vec2) > 0:
        counts2, edges2 = np.histogram(vec2, bins=bins, density=not plot_freq)
        widths = np.diff(edges2)
        ax.bar(edges2[:-1], -counts2, width=widths, align="edge",
               color=color2, alpha=transparency, edgecolor="white", linewidth=0.3,
               label=label2)

    # Zero line
    if zero_line:
        ax.axhline(y=0, color=zero_line_color, linestyle="--", linewidth=1.5)

    # Make y-axis symmetric labels: vec2 is drawn below zero, so the tick text
    # shows |value|. Ticks must be pinned with set_yticks first, otherwise
    # matplotlib warns and the labels can drift off the ticks they describe.
    # int() also has to go: in density mode (plot_freq=False) every tick is a
    # fraction, so truncating turned the whole axis into a column of "0"s.
    yticks = ax.get_yticks()
    ylim_before = ax.get_ylim()
    if all(float(t).is_integer() for t in yticks):
        labels = [f"{abs(t):.0f}" for t in yticks]
    else:
        labels = [f"{abs(t):g}" for t in yticks]
    ax.set_yticks(yticks)
    ax.set_yticklabels(labels)
    ax.set_ylim(ylim_before)   # set_yticks can widen the view; keep the data range

    # Text labels
    ylim = ax.get_ylim()
    if label1 and len(vec1) > 0:
        ax.text(vec_max * 0.7, ylim[1] * 0.8, label1, fontsize=9)
    if label2 and len(vec2) > 0:
        ax.text(vec_max * 0.7, ylim[0] * 0.8, label2, fontsize=9)

    ax.set_xlim(0, vec_max * 1.05)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title)

    return ax
