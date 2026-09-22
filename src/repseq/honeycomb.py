"""Honeycomb mosaic plot of a clonal repertoire.

One clone is drawn as a hexagonal cluster of small hexagons; one small hexagon
is one sequence, coloured by whatever category that sequence belongs to
(tissue/cell type, binding specificity, mAb spike-in, ...). Clones are packed
largest-first along an Archimedean spiral, so expanded clones sit in the middle
and the rare ones fan out around them.

Unlike a bar chart of clone sizes, this keeps *composition* visible: a clone
that is half memory B cell and half plasma cell reads at a glance, and a mAb
that falls inside a large repertoire clone is a coloured cell inside that
clone's patch rather than a separate row.

Ported from the bcr_snu honeycomb notebooks, with the packing and hex-spiral
logic kept and the broken branches repaired (see get_internal_hex_offsets and
pack_clones for what changed).

Typical use::

    from repseq.clone_info import summarize_clone
    from repseq.honeycomb import counts_to_dict, pack_clones, plot_honeycomb

    summary = summarize_clone(db, col_clone="clone_id",
                              col_vec=["seq_type", "tissue"],
                              order_by_size="decreasing")
    summary = counts_to_dict(summary, list(color_map))
    layout = pack_clones(summary)
    plot_honeycomb(layout, color_map, save_path="honeycomb.pdf")
"""

from __future__ import annotations

import logging
import time
from collections import defaultdict
from typing import Mapping, Optional, Sequence

import numpy as np
import pandas as pd

log = logging.getLogger(__name__)

__all__ = [
    "get_internal_hex_offsets",
    "spiral_points",
    "counts_to_dict",
    "add_keyword_counts",
    "pack_clones",
    "plot_honeycomb",
]

UNKNOWN_COLOR = "#E0E0E0"

# (n_points, rotation, fill_mode) -> coordinates. Clone sizes repeat heavily in
# a repertoire (thousands of singletons), so the same layout is asked for over
# and over.
_shape_cache: dict[tuple, np.ndarray] = {}

_SQRT3 = np.sqrt(3.0)
# Unit steps around a hexagonal lattice, counter-clockwise from due east.
_DIRECTIONS = np.array([
    (1.0, 0.0), (0.5, _SQRT3 / 2), (-0.5, _SQRT3 / 2),
    (-1.0, 0.0), (-0.5, -_SQRT3 / 2), (0.5, -_SQRT3 / 2),
])


def get_internal_hex_offsets(
    n_points: int,
    hex_rotation: float = 30.0,
    fill_mode: str = "top_down",
) -> np.ndarray:
    """Lattice coordinates for ``n_points`` cells packed into a hexagon.

    fill_mode:
      ``spiral_ccw`` / ``spiral_cw`` -- rings outward from the centre.
      ``top_down`` (default) -- same ring positions, then re-sorted into
      reading order (top row left-to-right, then the next row down), so the
      colour sequence in a clone runs top-to-bottom instead of spiralling.

    The original had a ``move_idx`` computed for the counter-clockwise case and
    then immediately overwritten, which made ``spiral_ccw`` silently identical
    to ``spiral_cw``. Direction order is now decided once, by reversing the
    direction table, and the traversal is the same for every mode.
    """
    key = (n_points, hex_rotation, fill_mode)
    cached = _shape_cache.get(key)
    if cached is not None:
        return cached

    if n_points <= 0:
        return np.zeros((0, 2))
    if n_points == 1:
        out = np.zeros((1, 2))
        _shape_cache[key] = out
        return out

    # Rings needed: ring L holds 6L cells, so 3L(L+1)+1 cells fit within L rings.
    layer = 0
    while (3 * layer * (layer + 1) + 1) < n_points:
        layer += 1

    # top_down wants a vertex pointing at 12 o'clock so rows sit flat.
    base_angle = 90.0 if fill_mode == "top_down" else 0.0
    theta = np.radians(hex_rotation + base_angle)
    c, s = np.cos(theta), np.sin(theta)
    directions = _DIRECTIONS @ np.array([[c, s], [-s, c]])
    if fill_mode in ("spiral_cw", "top_down"):
        directions = directions[::-1]

    coords = np.zeros((n_points, 2))
    pos = np.zeros(2)
    idx = 1
    for ring in range(1, layer + 1):
        pos = pos + directions[4]          # step out to the start of this ring
        for i in range(6):
            for _ in range(ring):
                if idx >= n_points:
                    break
                pos = pos + directions[i]
                coords[idx] = pos
                idx += 1
            if idx >= n_points:
                break
        if idx >= n_points:
            break

    if fill_mode == "top_down":
        coords = coords[np.lexsort((coords[:, 0], -coords[:, 1]))]

    _shape_cache[key] = coords
    return coords


def spiral_points(n_points: int, gap: float = 0.5) -> np.ndarray:
    """Archimedean spiral used as the search path for clone centres."""
    idx = np.arange(1, n_points + 1)
    thetas = np.sqrt(4 * np.pi * idx)
    rs = (gap / (2 * np.pi)) * thetas
    return np.column_stack([rs * np.cos(thetas), rs * np.sin(thetas)])


def counts_to_dict(
    df: pd.DataFrame,
    count_cols: Sequence[str],
    out_col: str = "color_counts",
) -> pd.DataFrame:
    """Collapse per-category count columns into one ``{category: n}`` column.

    Zero counts are dropped, which is what keeps the per-clone dicts small on a
    repertoire with many categories and mostly-singleton clones.
    """
    missing = [c for c in count_cols if c not in df.columns]
    if missing:
        raise ValueError(f"Missing count columns: {missing}")

    out = df.copy()
    counts = out[list(count_cols)].fillna(0)
    out[out_col] = [
        {c: int(v) for c, v in row.items() if v > 0}
        for row in counts.to_dict(orient="records")
    ]
    return out


def add_keyword_counts(
    df_summary: pd.DataFrame,
    df_original: pd.DataFrame,
    keywords: Sequence[str],
    search_col: str,
    join_key: str = "clone_id",
    prefix: str = "",
) -> pd.DataFrame:
    """Per-clone count of sequences whose ``search_col`` contains each keyword.

    For multi-label fields — a mAb recorded as binding both influenza and a
    pneumococcal antigen — where one sequence must count toward several
    categories, so a groupby on the raw column would not do.
    """
    out = df_summary.copy()
    haystack = df_original[search_col].astype(str)

    for keyword in keywords:
        if not str(keyword).strip():
            raise ValueError("Empty keyword")
        col_name = f"{prefix}{str(keyword).replace(' ', '_')}"
        hits = df_original.loc[haystack.str.contains(keyword, na=False, regex=False)]
        per_clone = hits.groupby(join_key).size()
        out[col_name] = out[join_key].map(per_clone).fillna(0).astype(int)
        if len(per_clone):
            log.debug("keyword %r: found in %d clones", keyword, len(per_clone))
    return out


def pack_clones(
    df_summary: pd.DataFrame,
    col_clone: str = "clone_id",
    col_size: str = "clone_size",
    col_dict: str = "color_counts",
    size_thresholds: Sequence[float] = (50, 10),
    gap: float = 0.5,
    center_gap: Optional[float] = None,
    center_count: int = 0,
    scale_factor: float = 0.72,
    max_search: int = 10_000_000,
) -> pd.DataFrame:
    """Find a non-overlapping centre for every clone, largest first.

    Clones are bucketed by ``size_thresholds`` (so the big ones are placed
    before the small ones regardless of input order), then each is walked along
    the spiral until it no longer collides with anything already placed.
    Collision candidates come from a coarse spatial grid rather than the full
    placed list, which is what keeps this usable at 10^5 clones.

    ``center_count``/``center_gap`` tighten the spacing for the first N clones,
    for a denser core.

    Returns one row per clone with ``gx``, ``gy``, ``r`` (visual radius),
    ``clone_size`` and the colour-count dict.

    Note: on the (practically unreachable) ``max_search`` cutoff the clone is
    placed anyway and a warning is logged. The original placed it silently,
    overlapping whatever was already there.
    """
    start = time.time()
    if df_summary.empty:
        return pd.DataFrame(columns=["gx", "gy", "r", col_size, col_dict, col_clone])
    for col in (col_clone, col_size, col_dict):
        if col not in df_summary.columns:
            raise ValueError(f"Missing column: {col!r}")

    # Bucket by size so large clones claim the centre.
    groups: list[pd.DataFrame] = []
    pool = df_summary.copy()
    for threshold in sorted(size_thresholds, reverse=True):
        mask = pool[col_size] >= threshold
        if mask.any():
            groups.append(pool[mask])
            pool = pool[~mask]
    if not pool.empty:
        groups.append(pool)

    n_total = len(df_summary)
    path = spiral_points(n_total * 100, gap=gap * 0.5)
    b_const = (gap * 0.5) / (2 * np.pi)

    placed: list[list] = []
    grid: dict[tuple[int, int], list[tuple[float, float, float]]] = defaultdict(list)
    grid_size = 50.0
    search_idx = 0
    clone_idx = 0

    for group in groups:
        ordered = group.sort_values(by=col_size, ascending=False)
        for _, row in ordered.iterrows():
            size = int(row[col_size])
            offsets = get_internal_hex_offsets(size)
            max_d = float(np.max(np.hypot(offsets[:, 0], offsets[:, 1]))) if len(offsets) else 0.0
            visual_r = max_d * scale_factor

            eff_gap = center_gap if (center_gap is not None and clone_idx < center_count) else gap
            collision_r = visual_r + scale_factor + (eff_gap * 0.6)

            while True:
                if search_idx < len(path):
                    gx, gy = path[search_idx]
                else:
                    # Spiral ran out: keep going analytically rather than stop.
                    t = np.sqrt(4 * np.pi * (search_idx + 1))
                    gx, gy = b_const * t * np.cos(t), b_const * t * np.sin(t)

                cell = (int(gx // grid_size), int(gy // grid_size))
                hit = False
                for dx in (-1, 0, 1):
                    for dy in (-1, 0, 1):
                        for px, py, pr in grid.get((cell[0] + dx, cell[1] + dy), ()):
                            reach = collision_r + pr
                            if abs(gx - px) > reach or abs(gy - py) > reach:
                                continue
                            if (gx - px) ** 2 + (gy - py) ** 2 < reach ** 2:
                                hit = True
                                break
                        if hit:
                            break
                    if hit:
                        break

                search_idx += 1
                if not hit:
                    break
                if search_idx > max_search:
                    log.warning(
                        "pack_clones: no free position for clone %s (size %d) after "
                        "%d probes; placing it overlapping", row[col_clone], size, max_search,
                    )
                    break

            placed.append([gx, gy, visual_r, size, row[col_dict], row[col_clone]])
            grid[cell].append((gx, gy, collision_r))
            clone_idx += 1

    log.info("pack_clones: placed %d clones in %.2fs", len(placed), time.time() - start)
    return pd.DataFrame(
        placed, columns=["gx", "gy", "r", col_size, col_dict, col_clone]
    )


def _names_for_clone(
    count_dict, size: int, color_map: Mapping[str, str]
) -> list[Optional[str]]:
    """Category name for each of a clone's ``size`` cells, in ``color_map`` key order.

    Categories are laid down in the order the caller listed them, so the same
    category occupies the same part of every clone and patches stay comparable.
    ``None`` marks a cell whose sequence matched no category (padded) — those
    render in ``UNKNOWN_COLOR``.
    """
    names: list[Optional[str]] = []
    if isinstance(count_dict, Mapping):
        for name in color_map:
            n = int(count_dict.get(name, 0) or 0)
            if n > 0:
                names.extend([name] * n)
    if len(names) > size:
        # More categorised sequences than cells means the counts disagree with
        # clone_size (double-counted multi-label sequences, usually).
        log.warning(
            "clone of size %d has %d categorised sequences; truncating. Check "
            "for categories that can apply to the same sequence twice.",
            size, len(names),
        )
        return names[:size]
    names.extend([None] * (size - len(names)))
    return names


def _colors_for_clone(
    count_dict, size: int, color_map: Mapping[str, str]
) -> list[str]:
    """Fill colour for each of a clone's ``size`` cells. See ``_names_for_clone``."""
    return [
        color_map[n] if n is not None else UNKNOWN_COLOR
        for n in _names_for_clone(count_dict, size, color_map)
    ]


def plot_honeycomb(
    layout_df: pd.DataFrame,
    color_map: Mapping[str, str],
    col_clone: str = "clone_id",
    col_size: str = "clone_size",
    col_dict: str = "color_counts",
    col_label: Optional[str] = None,
    label_fontsize: float = 7.0,
    clone_rotation: float = 0.0,
    cell_scale: float = 0.72,
    edge_color: str = "white",
    edge_width: Optional[float] = None,
    hollow_categories: Optional[Sequence[str]] = None,
    hollow_edge_width: float = 0.6,
    highlight_categories: Optional[Sequence[str]] = None,
    highlight_scale: float = 1.8,
    highlight_edge_color: str = "black",
    highlight_edge_width: float = 1.0,
    figsize: Optional[tuple[float, float]] = None,
    bg_color: str = "white",
    title: Optional[str] = None,
    show_title: bool = True,
    legend: bool = True,
    save_path: Optional[str] = None,
    dpi: int = 300,
    show: bool = False,
    ax=None,
):
    """Render a packed layout as a honeycomb mosaic.

    Every sequence becomes one small hexagon, drawn through a single
    ``PolyCollection`` — one artist for the whole figure, so a repertoire of
    10^5 sequences still renders.

    ``col_label`` names a column whose non-empty values are written across the
    clone (leave ``None`` for no labels).

    ``hollow_categories`` names ``color_map`` keys that should draw as an
    outline in that category's colour rather than a solid fill — e.g. pair
    "Ad_GC"/"To_GC" on the same hue and mark only "To_GC" hollow, so colour
    still reads as cell type and fill/outline reads as tissue.

    ``highlight_categories`` names ``color_map`` keys that are rare against a
    large background (a handful of mAb sequences among tens of thousands of
    repertoire cells, say): those cells draw ``highlight_scale``x larger with
    a bold outline, in their own collection drawn on top, so they read at a
    glance instead of vanishing at normal cell size.

    Returns ``(fig, ax)``.
    """
    import matplotlib.patches as mpatches
    import matplotlib.patheffects as pe
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection

    if layout_df.empty:
        raise ValueError("layout_df is empty; nothing to draw")

    hollow = set(hollow_categories or ())

    xs, ys, names = [], [], []
    theta = np.radians(clone_rotation)
    cos_t, sin_t = np.cos(theta), np.sin(theta)

    for row in layout_df[["gx", "gy", col_size, col_dict]].itertuples(index=False):
        gx, gy, size, cdict = row[0], row[1], int(row[2]), row[3]
        names.extend(_names_for_clone(cdict, size, color_map))

        offsets = get_internal_hex_offsets(size, hex_rotation=60)
        rx = offsets[:, 0] * cos_t - offsets[:, 1] * sin_t
        ry = offsets[:, 0] * sin_t + offsets[:, 1] * cos_t
        xs.append(rx * cell_scale + gx)
        ys.append(ry * cell_scale + gy)

    final_x = np.concatenate(xs)
    final_y = np.concatenate(ys)
    n_seqs = len(final_x)

    highlight = set(highlight_categories or ())
    is_hl = np.array([n in highlight for n in names])
    hex_r = cell_scale * 0.55
    radius_per_cell = np.where(is_hl, hex_r * highlight_scale, hex_r)
    angles = np.radians(np.arange(0, 360, 60))
    unit_hex = np.column_stack([np.cos(angles), np.sin(angles)])
    verts = (
        unit_hex[np.newaxis, :, :] * radius_per_cell[:, np.newaxis, np.newaxis]
        + np.column_stack([final_x, final_y])[:, None, :]
    )

    if ax is None:
        if figsize is None:
            side = max(15, min(40, int(np.sqrt(n_seqs) / 15)))
            figsize = (side, side)
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure

    # Hairlines vanish into mush once there are tens of thousands of cells, so
    # the default thins them out; edge_width overrides that for figures printed
    # large, where a visible cell border is what separates neighbouring clones.
    lw = edge_width if edge_width is not None else (0.1 if n_seqs < 50_000 else 0.0)

    facecolors = [
        "none" if n in hollow else (color_map[n] if n is not None else UNKNOWN_COLOR)
        for n in names
    ]
    edgecolors = [
        highlight_edge_color if n in highlight
        else (color_map[n] if n in hollow else edge_color)
        for n in names
    ]
    linewidths = [
        highlight_edge_width if n in highlight
        else (hollow_edge_width if n in hollow else lw)
        for n in names
    ]

    # Highlighted cells (rare categories against a large background) go in
    # their own collection, added after the main one, so they draw on top
    # instead of getting buried under a neighbouring clone's cells.
    normal_idx = ~is_hl
    ax.add_collection(
        PolyCollection(
            verts[normal_idx],
            facecolors=[c for c, keep in zip(facecolors, normal_idx) if keep],
            edgecolors=[c for c, keep in zip(edgecolors, normal_idx) if keep],
            linewidths=[w for w, keep in zip(linewidths, normal_idx) if keep],
            closed=True,
        )
    )
    if is_hl.any():
        ax.add_collection(
            PolyCollection(
                verts[is_hl],
                facecolors=[c for c, keep in zip(facecolors, is_hl) if keep],
                edgecolors=[c for c, keep in zip(edgecolors, is_hl) if keep],
                linewidths=[w for w, keep in zip(linewidths, is_hl) if keep],
                closed=True, zorder=5,
            )
        )
    ax.set_facecolor(bg_color)

    if legend:
        handles = []
        for k, c in color_map.items():
            if k in hollow:
                handles.append(mpatches.Patch(facecolor="none", edgecolor=c,
                                               linewidth=1.4, label=k))
            elif k in highlight:
                handles.append(mpatches.Patch(
                    facecolor=c,
                    edgecolor=highlight_edge_color if highlight_edge_width > 0 else "none",
                    linewidth=1.8, label=k,
                ))
            else:
                handles.append(mpatches.Patch(facecolor=c, edgecolor="none", label=k))
        ax.legend(
            handles=handles,
            title="Category",
            loc="upper left", bbox_to_anchor=(1.01, 1.0),
            fontsize=9, frameon=False,
        )

    if col_label and col_label in layout_df.columns:
        labelled = layout_df[
            layout_df[col_label].notna()
            & (layout_df[col_label].astype(str).str.strip() != "")
        ]
        for row in labelled.itertuples(index=False):
            d = dict(zip(labelled.columns, row))
            txt = ax.text(
                d["gx"], d["gy"], str(d[col_label]), ha="center", va="center",
                fontsize=label_fontsize, color="white", fontweight="bold", zorder=20,
            )
            txt.set_path_effects([pe.withStroke(linewidth=2.5, foreground="black")])

    ax.autoscale_view()
    ax.set_aspect("equal")
    ax.axis("off")
    if show_title:
        ax.set_title(
            f"{title + ', ' if title else ''}{len(layout_df):,} clones, {n_seqs:,} sequences",
            fontsize=14,
        )
    fig.tight_layout()

    if save_path:
        # TIFF for journals that demand raster at a stated dpi; EPS/PDF/SVG stay
        # vector, where dpi only affects any rasterised element.
        kwargs = {"bbox_inches": "tight", "dpi": dpi}
        if str(save_path).lower().endswith((".tif", ".tiff")):
            kwargs["pil_kwargs"] = {"compression": "tiff_lzw"}
        fig.savefig(save_path, **kwargs)
        log.info("wrote %s (dpi=%s)", save_path, dpi)
    if show:
        plt.show()
    return fig, ax
