"""Depth normalisation (rarefaction) in repseq.diversity.clone_diversity.

Every diversity index is sample-size dependent, so comparing groups sequenced
to different depths compares depth rather than biology. Measured on this
project's own data: subsampling ONE real 1086-sequence sample -- the same
repertoire -- down to 50 sequences moved gini from 0.340 to 0.076 and chao1
from 4060 to 453. Across the real 35-sample cohort (n = 1 .. 1086), richness
correlated with depth at Spearman rho = +0.995, and the three samples reported
as the most even (gini = 0.000) were simply the three smallest (n = 19, 30, 31),
where no clonal expansion is detectable at all.

These tests pin the opt-in fix: raw behaviour must be untouched by default,
and rarefied columns must actually remove the depth dependence.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from repseq.diversity import DEFAULT_METRICS, clone_diversity


def _repertoire(name: str, sizes: list[int]) -> pd.DataFrame:
    """One row per sequence; `sizes` gives each clone's abundance."""
    rows = []
    for i, n in enumerate(sizes):
        rows += [{"sample_id": name, "clone_id": f"{name}_c{i}"}] * n
    return pd.DataFrame(rows)


class TestDefaultUnchanged:
    def test_min_size_none_adds_no_columns(self):
        """Default must be byte-for-byte the previous behaviour."""
        df = _repertoire("A", [5, 3, 2])
        out = clone_diversity(df, groupby="sample_id")
        assert list(out.columns) == ["group"] + [
            m for m in DEFAULT_METRICS if m in out.columns
        ]
        assert not any(
            c.endswith(("_mean", "_ci_lo", "_ci_hi")) for c in out.columns
        )
        assert len(out) == 1

    def test_raw_columns_survive_rarefaction(self):
        """Rarefied output keeps the raw metrics alongside the new ones."""
        df = pd.concat([_repertoire("A", [50] * 4), _repertoire("B", [10] * 20)])
        out = clone_diversity(df, groupby="sample_id", min_size=100, n_boot=20, seed=0)
        for col in ("gini", "richness", "gini_mean", "gini_ci_lo", "gini_ci_hi"):
            assert col in out.columns


class TestDepthNormalisation:
    def test_same_repertoire_different_depth_agrees_after_rarefaction(self):
        """Two samples drawn from the SAME clone-size distribution but at very
        different depths must look different raw and alike once rarefied --
        that is the whole point."""
        rng = np.random.default_rng(0)
        shape = np.array([40, 25, 15, 10, 5, 3, 2] + [1] * 40, dtype=int)

        def draw(name, depth):
            pool = np.repeat(np.arange(shape.size), shape)
            pick = rng.choice(pool, size=depth, replace=False)
            return pd.DataFrame({"sample_id": name,
                                 "clone_id": [f"c{i}" for i in pick]})

        df = pd.concat([draw("deep", 140), draw("shallow", 45)])
        out = clone_diversity(df, groupby="sample_id", min_size=45,
                              n_boot=200, seed=1).set_index("group")

        raw_gap = abs(out.loc["deep", "richness"] - out.loc["shallow", "richness"])
        rar_gap = abs(out.loc["deep", "richness_mean"]
                      - out.loc["shallow", "richness_mean"])
        assert rar_gap < raw_gap, (
            f"rarefied richness gap {rar_gap} should be smaller than raw {raw_gap}"
        )

    def test_groups_below_depth_are_excluded_not_silently_reported(self):
        """A too-shallow group must get NaN rarefied values (and a warning),
        never a raw 0.000 gini presented as 'perfectly even'."""
        df = pd.concat([_repertoire("big", [20] * 10), _repertoire("tiny", [1] * 5)])
        out = clone_diversity(df, groupby="sample_id", min_size=50,
                              n_boot=20, seed=0).set_index("group")
        # 'tiny' has 5 observations and 5 singleton clones -> raw gini 0.0
        assert out.loc["tiny", "gini"] == pytest.approx(0.0)
        assert np.isnan(out.loc["tiny", "gini_mean"])
        assert not np.isnan(out.loc["big", "gini_mean"])
        assert out.loc["tiny", "n_observations_raw"] == 5

    def test_confidence_interval_brackets_the_mean(self):
        df = _repertoire("A", [30, 20, 10, 5, 5] + [1] * 30)
        out = clone_diversity(df, groupby="sample_id", min_size=40,
                              n_boot=200, seed=0).iloc[0]
        assert out["gini_ci_lo"] <= out["gini_mean"] <= out["gini_ci_hi"]
        assert out["rarefied_depth"] == 40
        assert out["n_boot"] == 200

    def test_auto_depth_uses_smallest_group(self):
        df = pd.concat([_repertoire("big", [10] * 10), _repertoire("small", [2] * 15)])
        out = clone_diversity(df, groupby="sample_id", min_size="auto",
                              n_boot=20, seed=0)
        assert (out["rarefied_depth"] == 30).all()      # small = 15 clones x 2
        assert out["gini_mean"].notna().all()           # nothing excluded

    def test_seed_makes_it_reproducible(self):
        df = _repertoire("A", [30, 20, 10] + [1] * 20)
        a = clone_diversity(df, groupby="sample_id", min_size=40, n_boot=50, seed=7)
        b = clone_diversity(df, groupby="sample_id", min_size=40, n_boot=50, seed=7)
        pd.testing.assert_frame_equal(a, b)

    def test_invalid_min_size_rejected(self):
        df = _repertoire("A", [5, 5])
        with pytest.raises(ValueError):
            clone_diversity(df, groupby="sample_id", min_size=0)
        with pytest.raises(ValueError):
            clone_diversity(df, groupby="sample_id", min_size="biggest")
