#!/usr/bin/env python3
"""Visualization functions: barplot, violin plot, kinetics.

Port of old/vis_barplot.R, old/vis_vioplot.R, old/vis_kinetics.R.
"""

from __future__ import annotations

from typing import Optional, Sequence

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.axes import Axes


# ---------------------------------------------------------------------------
# Barplot (port of barplot_2)
# ---------------------------------------------------------------------------

def barplot(
    tab: np.ndarray | list,
    ylim: tuple[float, float],
    labels: Optional[Sequence[str]] = None,
    bar_names: Optional[Sequence[str]] = None,
    colors: Optional[Sequence] = None,
    segment_labels: Optional[Sequence[str]] = None,
    text_labels: Optional[Sequence[str]] = None,
    text_cex: float = 9,
    ylabel: str = "",
    ax: Optional[Axes] = None,
) -> Axes:
    """Enhanced barplot supporting 1-D vector or 2-D stacked matrix.

    Args:
        tab: 1-D array (simple bar) or 2-D array (rows=bars, cols=segments).
        ylim: Y-axis range (min, max).
        labels: X-axis labels for each bar.
        bar_names: Same as labels (alias).
        colors: Bar/segment colors.
        segment_labels: Legend labels for stacked segments.
        text_labels: Text labels on top of bars.
        text_cex: Font size for text labels.
        ylabel: Y-axis label.
        ax: Matplotlib Axes. Created if None.

    Returns:
        Matplotlib Axes.
    """
    tab = np.asarray(tab)
    if ax is None:
        _, ax = plt.subplots()

    if labels is None:
        labels = bar_names

    if tab.ndim == 1:
        n = len(tab)
        x = np.arange(n)
        c = colors if colors is not None else [f"C{i}" for i in range(n)]
        ax.bar(x, tab, color=c, edgecolor="none")
        if labels is not None:
            ax.set_xticks(x)
            ax.set_xticklabels(labels, rotation=90)
    else:
        n_bars, n_seg = tab.shape
        x = np.arange(n_bars)
        c = colors if colors is not None else [f"C{i}" for i in range(n_seg)]
        bottom = np.zeros(n_bars)
        for j in range(n_seg):
            label = segment_labels[j] if segment_labels is not None else None
            ax.bar(x, tab[:, j], bottom=bottom, color=c[j], edgecolor="none", label=label)
            bottom += tab[:, j]
        if segment_labels is not None:
            ax.legend(fontsize=8)
        if labels is not None:
            ax.set_xticks(x)
            ax.set_xticklabels(labels, rotation=90)

    ax.set_ylim(ylim)
    ax.set_ylabel(ylabel)

    if text_labels is not None:
        tops = tab if tab.ndim == 1 else tab.sum(axis=1)
        for i, txt in enumerate(text_labels):
            ax.text(i, ylim[1] * 0.98, str(txt), ha="center", va="top", fontsize=text_cex)

    return ax


# ---------------------------------------------------------------------------
# Violin / Box plot (port of vioplot_2 and vioplotLst)
# ---------------------------------------------------------------------------

def vioplot(
    vec_list: Sequence[np.ndarray | list | None],
    ylim: Optional[tuple[float, float]] = None,
    names: Optional[Sequence[str]] = None,
    ylabel: str = "",
    title: str = "",
    use_boxplot: bool = False,
    show_points: bool = False,
    point_colors: Optional[Sequence] = None,
    point_size: float = 3,
    point_jitter: float = 0.1,
    vio_color: str = "white",
    med_color: str = "hotpink",
    box_color: str = "darkgoldenrod",
    y_horiz: Optional[float] = None,
    y_horiz_color: str = "firebrick",
    count_fontsize: float = 8,
    ax: Optional[Axes] = None,
) -> Axes:
    """Violin or box plot with sample counts at the top.

    Args:
        vec_list: List of numeric arrays (None entries are empty groups).
        ylim: Y-axis limits. Auto-calculated if None.
        names: X-axis labels.
        ylabel: Y-axis label.
        title: Plot title.
        use_boxplot: Use boxplot instead of violin plot.
        show_points: Overlay raw data points.
        point_colors: Per-group point colors.
        point_size: Size of data points.
        point_jitter: Jitter amount for points.
        vio_color: Violin fill color.
        med_color: Median marker color.
        box_color: IQR box/rectangle color.
        y_horiz: Horizontal reference line.
        y_horiz_color: Color of reference line.
        count_fontsize: Font size for n labels.
        ax: Matplotlib Axes. Created if None.

    Returns:
        Matplotlib Axes.
    """
    n = len(vec_list)
    if ax is None:
        _, ax = plt.subplots()

    # Compute ylim from data if not provided
    if ylim is None:
        all_vals = [v for v in vec_list if v is not None and len(v) > 0]
        if all_vals:
            flat = np.concatenate([np.asarray(v) for v in all_vals])
            ylim = (0, np.nanmax(flat) * 1.1)
        else:
            ylim = (0, 1)

    positions = list(range(1, n + 1))

    # Filter valid data
    valid_data = []
    valid_pos = []
    for i, v in enumerate(vec_list):
        if v is not None and len(v) > 0:
            arr = np.asarray(v, dtype=float)
            arr = arr[~np.isnan(arr)]
            if len(arr) > 0:
                valid_data.append(arr)
                valid_pos.append(positions[i])

    if valid_data:
        if use_boxplot:
            bp = ax.boxplot(valid_data, positions=valid_pos, widths=0.5, patch_artist=True)
            for patch in bp["boxes"]:
                patch.set_facecolor(vio_color)
            for median_line in bp["medians"]:
                median_line.set_color(med_color)
                median_line.set_linewidth(2)
        else:
            if len(valid_data) > 0:
                vp = ax.violinplot(valid_data, positions=valid_pos, showmedians=False, showextrema=False)
                for body in vp["bodies"]:
                    body.set_facecolor(vio_color)
                    body.set_edgecolor("black")
                    body.set_alpha(0.7)

                # Add box + median overlay
                for data, pos in zip(valid_data, valid_pos):
                    q1, med, q3 = np.percentile(data, [25, 50, 75])
                    iqr = q3 - q1
                    whisker_lo = max(data.min(), q1 - 1.5 * iqr)
                    whisker_hi = min(data.max(), q3 + 1.5 * iqr)
                    ax.vlines(pos, whisker_lo, whisker_hi, color="black", linewidth=1)
                    ax.add_patch(plt.Rectangle((pos - 0.1, q1), 0.2, iqr, facecolor=box_color, edgecolor="black", linewidth=1))
                    ax.plot(pos, med, "D", color=med_color, markersize=6, zorder=5)

    # Show raw points
    if show_points:
        for i, v in enumerate(vec_list):
            if v is not None and len(v) > 0:
                arr = np.asarray(v, dtype=float)
                arr = arr[~np.isnan(arr)]
                if len(arr) > 0:
                    x_jitter = positions[i] + np.random.uniform(-point_jitter, point_jitter, size=len(arr))
                    c = point_colors[i] if point_colors is not None else "gray"
                    ax.scatter(x_jitter, arr, s=point_size, c=c, alpha=0.5, zorder=3)

    # Count labels
    for i, v in enumerate(vec_list):
        count = len(v) if v is not None else 0
        ax.text(positions[i], ylim[1], str(count), ha="center", va="top", fontsize=count_fontsize)

    ax.set_ylim(ylim)
    ax.set_xlim(0.5, n + 0.5)
    if names is not None:
        ax.set_xticks(positions)
        ax.set_xticklabels(names, rotation=90)
    ax.set_ylabel(ylabel)
    ax.set_title(title)

    if y_horiz is not None:
        ax.axhline(y=y_horiz, color=y_horiz_color, linestyle="--", linewidth=1.5)

    return ax


# ---------------------------------------------------------------------------
# Kinetics (port of vis_kinetics.R)
# ---------------------------------------------------------------------------

def get_onset(
    df: pd.DataFrame,
    vec_col_tp: Sequence[str],
) -> dict:
    """Determine the onset (first detection) timepoint for each clone.

    Args:
        df: DataFrame with timepoint count columns (rows = clones).
        vec_col_tp: Timepoint column names, ordered early → late.

    Returns:
        dict with:
          - vec_onset: Series of onset timepoint labels.
          - vec_order_by_onset: Index array to reorder df by onset.
    """
    missing = [c for c in vec_col_tp if c not in df.columns]
    if missing:
        raise ValueError(f"Missing columns: {missing}")
    if len(vec_col_tp) < 2:
        raise ValueError("Need at least 2 timepoints")

    bin_mtx = df[list(vec_col_tp)] > 0
    onset_idx = np.full(len(df), -1, dtype=int)

    for i, tp in enumerate(vec_col_tp):
        if i == 0:
            mask = bin_mtx.iloc[:, 0]
        elif i == 1:
            mask = bin_mtx.iloc[:, 1] & ~bin_mtx.iloc[:, 0]
        else:
            mask = bin_mtx.iloc[:, i] & (bin_mtx.iloc[:, :i].sum(axis=1) == 0)
        onset_idx[mask.values] = i

    assert (onset_idx >= 0).all(), "Some clones have no detected timepoint"

    vec_onset = pd.Series([vec_col_tp[i] for i in onset_idx], index=df.index)
    vec_order = np.argsort(onset_idx, kind="stable")

    return {"vec_onset": vec_onset, "vec_order_by_onset": vec_order}


def prep_kinetics_df(
    df: pd.DataFrame,
    vec_col_tp: Sequence[str],
    single_last: bool = True,
) -> pd.DataFrame:
    """Prepare a DataFrame for visualizing temporal kinetics of clones.

    Adds onset, single, percentage, and cumulative percentage columns.

    Args:
        df: DataFrame with timepoint count columns.
        vec_col_tp: Timepoint column names, ordered early → late.
        single_last: Place single-timepoint clones last.

    Returns:
        Reordered DataFrame with added columns.
    """
    if len(vec_col_tp) < 2:
        raise ValueError("Need at least 2 timepoints")

    result = df.copy()

    # Onset
    onset_info = get_onset(result, vec_col_tp)
    result["onset"] = onset_info["vec_onset"].values
    result = result.iloc[onset_info["vec_order_by_onset"]].reset_index(drop=True)

    # Single-timepoint clones
    tp_data = result[list(vec_col_tp)]
    result["single"] = (tp_data > 0).sum(axis=1) == 1

    if single_last:
        result = result.sort_values("single", kind="stable").reset_index(drop=True)

    # Percentage and cumulative percentage columns
    for tp in vec_col_tp:
        total = result[tp].sum()
        if total > 0:
            result[f"{tp}_perc"] = result[tp] / total * 100
            result[f"{tp}_perc_cumu"] = result[tp].cumsum() / total * 100
        else:
            result[f"{tp}_perc"] = 0.0
            result[f"{tp}_perc_cumu"] = 0.0

    return result


def plot_kinetics(
    df: pd.DataFrame,
    vec_col_perc_cumu: Sequence[str],
    vec_color: Sequence,
    vec_label_tp: Optional[Sequence[str]] = None,
    ymax: Optional[float] = None,
    col_border: Optional[str] = None,
    lwd_border: float = 0.5,
    ax: Optional[Axes] = None,
) -> Axes:
    """Visualize temporal kinetics of clones as stacked area/polygon.

    Args:
        df: DataFrame from prep_kinetics_df.
        vec_col_perc_cumu: Cumulative percentage column names.
        vec_color: Color per clone (matches df rows).
        vec_label_tp: X-axis labels for timepoints.
        ymax: Upper y-axis limit.
        col_border: Polygon border color.
        lwd_border: Border line width.
        ax: Matplotlib Axes.

    Returns:
        Matplotlib Axes.
    """
    missing = [c for c in vec_col_perc_cumu if c not in df.columns]
    if missing:
        raise ValueError(f"Missing columns: {missing}")

    n_tp = len(vec_col_perc_cumu)
    x = np.arange(1, n_tp + 1)

    if ymax is None:
        ymax = df[list(vec_col_perc_cumu)].max().max()

    if ax is None:
        _, ax = plt.subplots()

    for i in range(len(df)):
        y_top = df[list(vec_col_perc_cumu)].iloc[i].values.astype(float)
        if i == 0:
            y_bot = np.zeros(n_tp)
        else:
            y_bot = df[list(vec_col_perc_cumu)].iloc[i - 1].values.astype(float)

        ax.fill_between(x, y_bot, y_top, color=vec_color[i],
                        edgecolor=col_border, linewidth=lwd_border)

    ax.set_xlim(0.5, n_tp + 0.5)
    ax.set_ylim(0, ymax * 1.01)

    if vec_label_tp is not None:
        ax.set_xticks(x)
        ax.set_xticklabels(vec_label_tp)
    ax.set_yticks([])

    # Scale bar
    ymax_actual = df[list(vec_col_perc_cumu)].max().max()
    scale_len = np.ceil(ymax_actual / 5) * 5 / 10
    mid = ymax / 2
    ax.plot([0.85, 0.85], [mid - scale_len / 2, mid + scale_len / 2], "k-", linewidth=1.5)
    ax.text(0.85, mid - scale_len / 2 * 1.1, f"{scale_len:.0f}%", ha="center", va="top", fontsize=8)

    return ax


# ---------------------------------------------------------------------------
# Spectratype (CDR3/junction length distribution)
# ---------------------------------------------------------------------------

def spectratype(
    df: "pd.DataFrame",
    length_col: str = "junction_length",
    seq_col: str = "junction",
    split_by: Optional[str] = None,
    normalize: bool = False,
) -> "pd.DataFrame":
    """CDR3/junction length distribution table (dandelion pl.spectratype).

    If ``length_col`` is absent it is derived from ``seq_col`` length.
    ``split_by`` (e.g. 'v_call', 'c_call', 'sample_id') stratifies the table
    into one column per category; otherwise a single 'count' column.

    Returns a DataFrame indexed by length.
    """
    work = df.copy()
    if length_col not in work.columns:
        if seq_col not in work.columns:
            raise ValueError(f"Need '{length_col}' or '{seq_col}' column.")
        work[length_col] = work[seq_col].astype(str).str.len()
    work = work[work[length_col].notna()]
    work[length_col] = work[length_col].astype(int)

    if split_by is None:
        tab = work[length_col].value_counts().sort_index().rename("count").to_frame()
    else:
        from repseq.vj import get_primary_gene
        cat = work[split_by]
        if split_by.endswith("_call"):
            # Primary call only: the composite "IGHV3-23,IGHV3-23D" label that a
            # naive gene extraction produces is not a real gene, and it removes
            # those rows from the real gene's column instead of adding to it.
            cat = cat.map(lambda x: get_primary_gene(x))
        # Drop rows with no call rather than bucketing them under a "nan" gene.
        keep = cat.notna()
        tab = pd.crosstab(work.loc[keep, length_col], cat[keep])

    if normalize:
        tab = tab.div(tab.values.sum())
    tab.index.name = length_col
    return tab


def plot_spectratype(
    spec: "pd.DataFrame",
    ax: Optional[Axes] = None,
    stacked: bool = True,
    title: str = "Spectratype",
    **kwargs,
) -> Axes:
    """Bar plot of a :func:`spectratype` table (length on x-axis)."""
    if ax is None:
        _, ax = plt.subplots(figsize=(7, 4))
    spec.plot(kind="bar", stacked=stacked, ax=ax, width=0.9, **kwargs)
    ax.set_xlabel(spec.index.name or "CDR3 length")
    ax.set_ylabel("count")
    ax.set_title(title)
    if spec.shape[1] > 8:
        ax.legend().remove()
    return ax
