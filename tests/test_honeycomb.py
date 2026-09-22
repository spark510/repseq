"""Tests for the honeycomb mosaic plot."""

import matplotlib
matplotlib.use("Agg")

import numpy as np
import pandas as pd
import pytest

from repseq.honeycomb import (
    UNKNOWN_COLOR,
    _colors_for_clone,
    add_keyword_counts,
    counts_to_dict,
    get_internal_hex_offsets,
    pack_clones,
    plot_honeycomb,
    spiral_points,
)


# --- hex lattice ------------------------------------------------------------

@pytest.mark.parametrize("n", [0, 1, 2, 7, 19, 37, 100, 331])
def test_offsets_are_distinct_and_correct_count(n):
    """Two sequences must never land on the same cell."""
    coords = get_internal_hex_offsets(n)
    assert len(coords) == n
    if n > 1:
        rounded = {(round(x, 6), round(y, 6)) for x, y in coords}
        assert len(rounded) == n


def test_offsets_are_compact():
    """Cells fill rings outward, so the radius grows like sqrt(n), not n."""
    r_small = np.max(np.hypot(*get_internal_hex_offsets(7).T))
    r_large = np.max(np.hypot(*get_internal_hex_offsets(200).T))
    assert r_small < r_large < 12 * r_small


def test_top_down_orders_cells_in_reading_order():
    coords = get_internal_hex_offsets(19, fill_mode="top_down")
    ys = coords[:, 1]
    assert ys[0] == pytest.approx(ys.max())      # first cell is on the top row
    assert ys[-1] == pytest.approx(ys.min())     # last cell on the bottom row
    # y never increases as we walk the list
    assert np.all(np.diff(ys) <= 1e-9)


def test_spiral_modes_differ():
    """Regression: spiral_ccw used to be silently identical to spiral_cw."""
    cw = get_internal_hex_offsets(19, fill_mode="spiral_cw")
    ccw = get_internal_hex_offsets(19, fill_mode="spiral_ccw")
    assert not np.allclose(cw, ccw)
    # both still describe the same set of lattice positions
    key = lambda a: sorted((round(x, 6), round(y, 6)) for x, y in a)
    assert key(cw) == key(ccw)


def test_offsets_are_cached():
    a = get_internal_hex_offsets(50)
    b = get_internal_hex_offsets(50)
    assert a is b


def test_spiral_points_grow_outward():
    pts = spiral_points(500, gap=0.5)
    radii = np.hypot(pts[:, 0], pts[:, 1])
    assert np.all(np.diff(radii) > 0)


# --- data preparation -------------------------------------------------------

def test_counts_to_dict_drops_zeros():
    df = pd.DataFrame({"clone_id": ["c1", "c2"], "a": [3, 0], "b": [0, 0], "c": [1, 5]})
    out = counts_to_dict(df, ["a", "b", "c"])
    assert out.loc[0, "color_counts"] == {"a": 3, "c": 1}
    assert out.loc[1, "color_counts"] == {"c": 5}


def test_counts_to_dict_rejects_missing_columns():
    with pytest.raises(ValueError, match="Missing count columns"):
        counts_to_dict(pd.DataFrame({"a": [1]}), ["a", "nope"])


def test_add_keyword_counts_handles_multi_label_values():
    """One sequence binding two antigens counts toward both."""
    seqs = pd.DataFrame({
        "clone_id": ["c1", "c1", "c2"],
        "binding": ["influenza@RSV", "influenza", "RSV"],
    })
    summary = pd.DataFrame({"clone_id": ["c1", "c2"]})
    out = add_keyword_counts(summary, seqs, ["influenza", "RSV"], "binding")

    assert out.set_index("clone_id").loc["c1", "influenza"] == 2
    assert out.set_index("clone_id").loc["c1", "RSV"] == 1
    assert out.set_index("clone_id").loc["c2", "influenza"] == 0


def test_add_keyword_counts_rejects_empty_keyword():
    with pytest.raises(ValueError, match="Empty keyword"):
        add_keyword_counts(pd.DataFrame({"clone_id": ["c"]}),
                           pd.DataFrame({"clone_id": ["c"], "b": ["x"]}), [""], "b")


# --- colour assignment ------------------------------------------------------

def test_colors_follow_color_map_order_not_dict_order():
    """Category order must be stable so patches are comparable between clones."""
    cmap = {"a": "#111111", "b": "#222222"}
    got = _colors_for_clone({"b": 1, "a": 2}, 3, cmap)
    assert got == ["#111111", "#111111", "#222222"]


def test_uncategorised_sequences_are_padded_grey():
    got = _colors_for_clone({"a": 1}, 4, {"a": "#111111"})
    assert got == ["#111111"] + [UNKNOWN_COLOR] * 3


def test_overcounted_categories_are_truncated_with_warning(caplog):
    with caplog.at_level("WARNING"):
        got = _colors_for_clone({"a": 5}, 2, {"a": "#111111"})
    assert len(got) == 2
    assert "categorised sequences" in caplog.text


# --- packing ----------------------------------------------------------------

def _summary(sizes):
    df = pd.DataFrame({
        "clone_id": [f"c{i}" for i in range(len(sizes))],
        "clone_size": sizes,
        "a": sizes,
    })
    return counts_to_dict(df, ["a"])


def test_packed_clones_do_not_overlap():
    layout = pack_clones(_summary([50, 30, 20, 10, 5, 3, 1, 1, 1]), gap=0.5)
    assert len(layout) == 9

    xy = layout[["gx", "gy"]].values
    r = layout["r"].values
    for i in range(len(xy)):
        for j in range(i + 1, len(xy)):
            d = np.hypot(*(xy[i] - xy[j]))
            assert d >= r[i] + r[j] - 1e-6, f"clones {i},{j} overlap"


def test_large_clones_are_placed_nearer_the_centre():
    layout = pack_clones(_summary([1] * 30 + [200]), gap=0.5)
    biggest = layout.loc[layout["clone_size"].idxmax()]
    median_r = np.median(np.hypot(layout["gx"], layout["gy"]))
    assert np.hypot(biggest["gx"], biggest["gy"]) < median_r


def test_pack_preserves_every_clone_and_its_counts():
    summary = _summary([7, 3, 1])
    layout = pack_clones(summary)
    assert set(layout["clone_id"]) == set(summary["clone_id"])
    assert layout.set_index("clone_id").loc["c0", "color_counts"] == {"a": 7}


def test_pack_empty_input():
    assert pack_clones(pd.DataFrame(columns=["clone_id", "clone_size", "color_counts"])).empty


def test_pack_rejects_missing_column():
    with pytest.raises(ValueError, match="Missing column"):
        pack_clones(pd.DataFrame({"clone_id": ["c"], "clone_size": [1]}))


# --- rendering --------------------------------------------------------------

def test_plot_draws_one_hexagon_per_sequence():
    layout = pack_clones(_summary([10, 5, 1]))
    fig, ax = plot_honeycomb(layout, {"a": "#ff0000"})

    coll = ax.collections[0]
    assert len(coll.get_paths()) == 16          # 10 + 5 + 1 sequences
    assert "3 clones, 16 sequences" in ax.get_title()


def test_plot_writes_a_file(tmp_path):
    layout = pack_clones(_summary([4, 2]))
    out = tmp_path / "hc.pdf"
    plot_honeycomb(layout, {"a": "#00ff00"}, save_path=str(out))
    assert out.is_file() and out.stat().st_size > 0


def test_plot_labels_only_non_empty_values():
    layout = pack_clones(_summary([5, 3]))
    layout["label"] = ["shown", ""]
    fig, ax = plot_honeycomb(layout, {"a": "#0000ff"}, col_label="label")
    assert [t.get_text() for t in ax.texts] == ["shown"]


def test_plot_rejects_empty_layout():
    with pytest.raises(ValueError, match="empty"):
        plot_honeycomb(pd.DataFrame(), {"a": "#000000"})


def test_cell_scale_reaches_the_packer():
    """Regression: --cell-scale only reached the renderer.

    Packing sizes each clone's radius from scale_factor, so leaving it at the
    default while drawing larger cells makes neighbouring patches overlap.
    """
    summary = _summary([20, 20, 20])
    small = pack_clones(summary, scale_factor=0.4)
    large = pack_clones(summary, scale_factor=1.2)
    assert (large["r"] > small["r"]).all()

    for layout in (small, large):
        xy, r = layout[["gx", "gy"]].values, layout["r"].values
        for i in range(len(xy)):
            for j in range(i + 1, len(xy)):
                assert np.hypot(*(xy[i] - xy[j])) >= r[i] + r[j] - 1e-6


def test_keyword_with_a_space_becomes_a_usable_category():
    """add_keyword_counts renames the column; the category list must follow."""
    seqs = pd.DataFrame({"clone_id": ["c1", "c1"], "binding": ["influenza A", "RSV"]})
    summary = pd.DataFrame({"clone_id": ["c1"], "clone_size": [2]})
    out = add_keyword_counts(summary, seqs, ["influenza A"], "binding")

    assert "influenza_A" in out.columns
    counts_to_dict(out, ["influenza_A"])          # must not raise
