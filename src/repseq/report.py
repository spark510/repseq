#!/usr/bin/env python3
"""Self-contained HTML summary report for one repseq pipeline run.

Scans a run directory produced by ``repseq.cli.pipeline`` (see STEP_NAMES /
BCRWorkflow.run there) and renders ONE standalone HTML file with:

  * a "Pipeline Funnel" section -- how many files/rows (sequences) survive
    each pipeline stage, with per-sample detail for the annotate stage and
    per-subject detail for the mutation stage;
  * a "Repertoire Summary" section -- diversity indices and V/J gene usage,
    computed on the fly from the combined mutation table;
  * a "Somatic Hypermutation" section -- SHM frequency distribution, isotype
    breakdown, clone size distribution, and (when there is enough signal) a
    BASELINe selection-strength table.

Real run layout this was written against (confirmed via
``runs/GSE211869_bcr/output/GSE211869_bcr`` and ``output/test_2026``), all
under ``{run_dir}/data/``::

    annotate_{run_type}/{sample_id}/{sample_id}_{db-pass,qc-pass,...}.tsv
    tigger/tigger_{chain}_{subject}.tsv
    partition/*.tsv
    dtn_calc/*.tsv
    infer_clone/*.tsv
    create_germline/*_{subject}_{chain}_germ-{pass,fail}.tsv
    collapse_dup/*.tsv                         (optional; run_collapse=True)
    mutation/mu_freq_{chain}_{subject}.tsv
    combined/mu_freq_{chain}_all_subjects.csv  (written by combine_mutation()
        in cli/pipeline.py -- CSV, not TSV)

Every scan here is glob-based and independent of pipeline internals (no
BCRWorkflow/config import, no samplesheet needed), so the report works from
just the on-disk run directory -- including a partial run produced by
``--stop-after``, where later stages simply have no output yet.
"""

from __future__ import annotations

import base64
import io
import logging
import re
from datetime import datetime
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from repseq.diversity import clone_diversity
from repseq.vj import get_primary_gene

log = logging.getLogger("repseq")

# Fixed-order categorical palette (CVD-validated hue order -- see the
# dataviz color-formula reference). Never cycled / never a generated hue;
# extra categories fold into "Other" instead of growing this list.
PALETTE = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100",
           "#e87ba4", "#008300", "#4a3aa7", "#e34948"]
BLUE = PALETTE[0]

# Mutation-frequency columns are written by add_mutation_columns() with a
# ``_{lo}_{hi}`` (or ``_full``) suffix depending on the run's
# heavy_segment_limits, e.g. "nuc_RS_freq_19_312" -- match the family, not an
# exact name.
MUTATION_FREQ_RE = re.compile(r"^(nuc_RS_freq|aa_R_freq)(_full|_\d+_\d+)?$")

# Stage -> (glob, filename substrings to EXCLUDE).
#
# partition/ holds both the per-subject tables and a `*_btwSubj.tsv` that
# re-lists every sequence in the run for the between-subject distance
# calculation. Globbing all of partition/*.tsv therefore counts the whole run
# twice -- verified on a real run: 27 per-subject files (113,249 rows) plus
# btwSubj (113,249 rows) = 226,498, exactly 2x the true count, which reads as
# "sequences doubled at the partition stage" in a table whose entire purpose
# is a monotonically shrinking funnel. Every multi-subject run has this file.
FUNNEL_STAGES: list[tuple[str, str, tuple[str, ...]]] = [
    ("annotate: IgBLAST/MakeDb pass", "annotate*/*/*_db-pass.tsv", ()),
    ("annotate: sequence QC pass", "annotate*/*/*_qc-pass.tsv", ()),
    ("tigger: genotyped", "tigger/tigger_*.tsv", ()),
    ("partition: grouped for clustering", "partition/*.tsv", ("btwSubj",)),
    ("infer_clone: clustered", "infer_clone/*.tsv", ("btwSubj",)),
    ("create_germline: pass", "create_germline/*germ-pass*.tsv", ()),
    ("collapse_duplicates: deduplicated", "collapse_dup/*.tsv", ()),
    ("mutation: SHM computed", "mutation/mu_freq_*.tsv", ()),
    ("combined: final table (all subjects)", "combined/mu_freq_*_all_subjects.csv", ()),
]


# ---------------------------------------------------------------------------
# small utilities
# ---------------------------------------------------------------------------

def _esc(s) -> str:
    return (str(s).replace("&", "&amp;").replace("<", "&lt;")
            .replace(">", "&gt;").replace('"', "&quot;"))


def _note(msg: str) -> str:
    return f'<p class="note">{_esc(msg)}</p>'


def _fig_to_data_uri(fig) -> str:
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=130, bbox_inches="tight")
    plt.close(fig)
    b64 = base64.b64encode(buf.getvalue()).decode("ascii")
    return f"data:image/png;base64,{b64}"


def _img_tag(fig, alt: str = "") -> str:
    return f'<img src="{_fig_to_data_uri(fig)}" alt="{_esc(alt)}">'


def _clean_str_series(s: pd.Series) -> pd.Series:
    """Normalize a column to real NaN for missing/empty/'nan'/'None' values.

    AIRR TSV/CSV round-trips can leave any of these representing "no value";
    treating only ``pandas`` NaN as missing would silently keep a stray
    literal ``"nan"`` string as if it were a real gene/isotype call.
    """
    out = s.astype(str).str.strip()
    out = out.replace({"": None, "nan": None, "None": None, "NaN": None, "<NA>": None})
    return out


def _count_rows(path: Path) -> Optional[int]:
    """Fast newline count minus header; None if the file can't be read."""
    try:
        with open(path, "rb") as fh:
            n = sum(1 for _ in fh)
        return max(n - 1, 0)
    except OSError as e:
        log.warning("could not count rows in %s: %s", path, e)
        return None


def _df_to_html_table(df: Optional[pd.DataFrame], float_format: str = "{:.4g}") -> str:
    if df is None or df.empty:
        return _note("No data.")
    fmt_df = df.copy()
    for col in fmt_df.columns:
        if pd.api.types.is_float_dtype(fmt_df[col]):
            fmt_df[col] = fmt_df[col].map(
                lambda v: "" if pd.isna(v) else float_format.format(v))
    table_html = fmt_df.to_html(index=False, border=0, na_rep="", classes="data-table",
                                 escape=True)
    return f'<div class="table-scroll">{table_html}</div>'


# ---------------------------------------------------------------------------
# scanning the run directory
# ---------------------------------------------------------------------------

def _scan_funnel(data_dir: Path) -> pd.DataFrame:
    rows = []
    for label, pattern, exclude in FUNNEL_STAGES:
        files = sorted(f for f in data_dir.glob(pattern)
                       if not any(x in f.name for x in exclude))
        if not files:
            rows.append({"stage": label, "n_files": 0, "n_rows": None})
            continue
        counts = [c for c in (_count_rows(f) for f in files) if c is not None]
        rows.append({
            "stage": label,
            "n_files": len(files),
            "n_rows": int(sum(counts)) if counts else None,
        })
    return pd.DataFrame(rows)


def _truncate(s: str, limit: int = 60) -> str:
    """Shorten a string for use as a plot tick label."""
    s = str(s)
    return s if len(s) <= limit else s[:limit - 1] + "…"


def _finite_numeric(s: pd.Series) -> pd.Series:
    """Coerce to float and keep only finite, plottable values.

    ``pd.to_numeric(errors="coerce").dropna()`` alone is not enough for
    matplotlib: ``dropna()`` keeps ``inf``/``-inf`` (hist raises "supplied
    range ... is not finite"), values near the float limit overflow the bin
    computation, and a ``bool``-dtype column is passed through by
    ``to_numeric`` unchanged (hist then raises on boolean subtraction). A
    hand-edited or third-party combined table can contain any of these.
    """
    out = pd.to_numeric(s, errors="coerce")
    out = out.astype("float64", copy=False)
    return out[np.isfinite(out)]


def _exists(path: Path) -> bool:
    """``Path.exists()`` that also treats an unreadable parent as "absent".

    CPython's ``Path.exists()`` only swallows ENOENT/ENOTDIR/EBADF/ELOOP --
    EACCES propagates. This report must never raise on a partial or
    permission-restricted run directory, so an unreadable path is reported as
    missing rather than crashing the whole report.
    """
    try:
        return path.exists()
    except OSError as e:
        log.warning("could not stat %s: %s", path, e)
        return False


def _scan_annotate_detail(data_dir: Path) -> Optional[pd.DataFrame]:
    rows = []
    for adir in sorted(data_dir.glob("annotate*")):
        if not adir.is_dir():
            continue
        try:
            sample_dirs = sorted(p for p in adir.iterdir() if p.is_dir())
        except OSError as e:
            log.warning("could not list %s: %s", adir, e)
            continue
        for sample_dir in sample_dirs:
            sample_id = sample_dir.name
            db_pass = sample_dir / f"{sample_id}_db-pass.tsv"
            qc_pass = sample_dir / f"{sample_id}_qc-pass.tsv"
            n_db = _count_rows(db_pass) if _exists(db_pass) else None
            n_qc = _count_rows(qc_pass) if _exists(qc_pass) else None
            retained_pct = (
                round(100.0 * n_qc / n_db, 1)
                if n_db and n_qc is not None and n_db > 0 else None
            )
            rows.append({
                "sample_id": sample_id,
                "annotate_dir": adir.name,
                "db_pass": n_db,
                "qc_pass": n_qc,
                "qc_retained_%": retained_pct,
            })
    if not rows:
        return None
    return pd.DataFrame(rows)


def _scan_mutation_detail(data_dir: Path) -> Optional[pd.DataFrame]:
    mutation_dir = data_dir / "mutation"
    files = sorted(mutation_dir.glob("mu_freq_*.tsv"))
    if not files:
        return None
    rows = [{"chain_subject": f.stem[len("mu_freq_"):], "n_rows": _count_rows(f)}
            for f in files]
    return pd.DataFrame(rows)


def _load_combined_mutation(data_dir: Path) -> dict[str, pd.DataFrame]:
    combined_dir = data_dir / "combined"
    out: dict[str, pd.DataFrame] = {}
    for f in sorted(combined_dir.glob("mu_freq_*_all_subjects.csv")):
        m = re.match(r"^mu_freq_(.+)_all_subjects$", f.stem)
        chain = m.group(1) if m else f.stem
        try:
            out[chain] = pd.read_csv(f, low_memory=False,
                                      dtype={"subject_id": str, "sample_id": str})
        except Exception as e:  # pragma: no cover - defensive
            log.warning("could not read %s: %s", f, e)
    return out


# ---------------------------------------------------------------------------
# rendering: header
# ---------------------------------------------------------------------------

def _render_header(run_id: str, run_dir: Path, generated_at: str,
                    n_subjects: Optional[int], n_samples: Optional[int],
                    combined: dict[str, pd.DataFrame]) -> str:
    chains = ", ".join(sorted(combined)) if combined else "n/a"
    stat_items = [
        ("Run ID", run_id),
        ("Run directory", str(run_dir)),
        ("Generated", generated_at),
        ("Subjects", n_subjects if n_subjects is not None else "n/a"),
        ("Samples", n_samples if n_samples is not None else "n/a"),
        ("Chains (combined table)", chains),
    ]
    stats_html = "".join(
        f'<div class="stat"><div class="stat-label">{_esc(k)}</div>'
        f'<div class="stat-value">{_esc(v)}</div></div>' for k, v in stat_items
    )
    return (
        '<header>\n'
        '  <h1>repseq pipeline report</h1>\n'
        f'  <div class="stats-grid">{stats_html}</div>\n'
        '</header>'
    )


# ---------------------------------------------------------------------------
# rendering: pipeline funnel
# ---------------------------------------------------------------------------

def _render_funnel_section(funnel_df: pd.DataFrame,
                            annotate_detail_df: Optional[pd.DataFrame],
                            mutation_detail_df: Optional[pd.DataFrame]) -> str:
    parts = ['<section>', '<h2>Pipeline Funnel</h2>']

    if funnel_df is None or funnel_df.empty or funnel_df["n_files"].sum() == 0:
        parts.append(_note(
            "Pipeline funnel not available for this run: no recognized stage "
            "output was found under data/. If this run has not started yet, "
            "or --stop-after was used before any output was written, this is "
            "expected."))
        parts.append('</section>')
        return "\n".join(parts)

    display = funnel_df.copy()
    display["n_rows"] = display["n_rows"].apply(
        lambda v: "not run" if pd.isna(v) else int(v))
    display["n_files"] = display["n_files"].apply(
        lambda v: "-" if v == 0 else int(v))
    display = display.rename(columns={
        "stage": "Stage", "n_files": "Files", "n_rows": "Rows (sequences)"})
    parts.append(_df_to_html_table(display))

    parts.append("<h3>Per-sample detail (annotate stage)</h3>")
    if annotate_detail_df is not None and not annotate_detail_df.empty:
        parts.append(_df_to_html_table(annotate_detail_df.rename(columns={
            "sample_id": "Sample", "annotate_dir": "Annotate dir",
            "db_pass": "MakeDb pass", "qc_pass": "QC pass"})))
    else:
        parts.append(_note("Per-sample annotate detail not available for this run."))

    parts.append("<h3>Per-subject detail (mutation stage)</h3>")
    if mutation_detail_df is not None and not mutation_detail_df.empty:
        parts.append(_df_to_html_table(mutation_detail_df.rename(columns={
            "chain_subject": "Chain / subject", "n_rows": "Rows"})))
    else:
        parts.append(_note("Per-subject mutation detail not available for this run."))

    parts.append('</section>')
    return "\n".join(parts)


# ---------------------------------------------------------------------------
# rendering: repertoire summary (diversity + gene usage)
# ---------------------------------------------------------------------------

def _render_gene_usage(df: pd.DataFrame, top_n: int) -> str:
    parts = []
    for col, label in (("v_call", "V gene usage"), ("j_call", "J gene usage")):
        if col not in df.columns:
            parts.append(_note(f"{label} not available: no {col} column."))
            continue
        # Primary call only: a composite "IGHV3-23,IGHV3-23D" bar is not a gene,
        # and it takes those sequences out of the real gene's bar -- which on
        # real 10x data pushed IGHV3-23 out of the top-N chart entirely.
        genes = _clean_str_series(df[col]).map(get_primary_gene).dropna()
        counts = genes.value_counts().head(top_n).sort_values()
        if counts.empty:
            parts.append(_note(f"{label} not available: no usable {col} values."))
            continue
        fig, ax = plt.subplots(figsize=(6, max(2.5, 0.32 * len(counts))))
        ax.barh(counts.index.astype(str), counts.values, color=BLUE)
        ax.set_xlabel("sequence count")
        ax.set_title(label)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        fig.tight_layout()
        parts.append(_img_tag(fig, alt=label))
    return "\n".join(parts)


def _render_repertoire_section(combined: dict[str, pd.DataFrame], top_n_genes: int) -> str:
    parts = ['<section>', '<h2>Repertoire Summary</h2>']

    if not combined:
        parts.append(_note(
            "Repertoire summary not available: no combined mutation table "
            "found under data/combined/ (this run may not have reached the "
            "mutation/combine_mutation stage yet)."))
        parts.append('</section>')
        return "\n".join(parts)

    for chain, df in combined.items():
        parts.append(f"<h3>Chain: {_esc(chain)}</h3>")

        if "clone_id" not in df.columns or df["clone_id"].dropna().empty:
            parts.append(_note("Diversity summary not available: no usable clone_id column."))
        else:
            groupby = None
            for cand in ("sample_id", "subject_id"):
                if cand in df.columns and df[cand].nunique(dropna=True) > 1:
                    groupby = cand
                    break
            try:
                div = clone_diversity(df, col_clone="clone_id", groupby=groupby)
                parts.append(_df_to_html_table(div))
            except Exception as e:
                log.warning("diversity computation failed for chain=%s: %s", chain, e)
                parts.append(_note(f"Diversity summary failed for this chain: {e}"))

        parts.append(_render_gene_usage(df, top_n_genes))

    parts.append('</section>')
    return "\n".join(parts)


# ---------------------------------------------------------------------------
# rendering: somatic hypermutation
# ---------------------------------------------------------------------------

def _render_baseline(df: pd.DataFrame, max_rows: int) -> str:
    required = ("germline_alignment", "sequence_alignment")
    missing = [c for c in required if c not in df.columns]
    if missing:
        return _note(
            "BASELINe selection-strength not available: missing column(s) "
            f"{missing}.")

    work = df.dropna(subset=list(required)).copy()
    work = work[(work["germline_alignment"].astype(str).str.len() > 0) &
                (work["sequence_alignment"].astype(str).str.len() > 0)]
    if len(work) < 10:
        return _note(
            "BASELINe selection-strength not available: fewer than 10 usable "
            "(germline_alignment, sequence_alignment) pairs in this run.")

    subsample_note = ""
    if max_rows is not None and max_rows > 0 and len(work) > max_rows:
        # Denominator is the ELIGIBLE pool (rows with usable alignments),
        # not len(df) -- the rows dropped above were never candidates.
        n_eligible = len(work)
        work = work.sample(n=max_rows, random_state=0)
        subsample_note = (
            f" (subsampled to {max_rows} of {n_eligible} eligible rows for runtime)"
        )

    group_col = None
    for cand in ("c_call", "sample_id", "subject_id"):
        if cand in work.columns and work[cand].notna().any():
            group_col = cand
            break

    try:
        from repseq.baseline import calc_baseline_for_db
        result = calc_baseline_for_db(work, col_group=group_col)
    except Exception as e:
        log.warning("BASELINe computation failed: %s", e)
        return _note(f"BASELINe selection-strength not available: computation failed ({e}).")

    if result is None or result.empty or result["sigma_mean"].dropna().empty:
        return _note(
            "BASELINe selection-strength not available: no selection PDF "
            "could be computed for this run's sequences (likely too few "
            "mutations).")

    html = [f"<h4>BASELINe selection strength{_esc(subsample_note)}</h4>"]
    if group_col:
        html.append(_note(f"Grouped by {group_col}."))
    display_result = result
    if group_col is None and len(result) > 50:
        display_result = result.head(50)
        html.append(_note(f"Showing first 50 of {len(result)} rows."))
    html.append(_df_to_html_table(display_result))
    return "\n".join(html)


def _render_shm_section(combined: dict[str, pd.DataFrame], baseline_max_rows: int) -> str:
    parts = ['<section>', '<h2>Somatic Hypermutation</h2>']

    if not combined:
        parts.append(_note(
            "SHM summary not available: no combined mutation table found "
            "under data/combined/."))
        parts.append('</section>')
        return "\n".join(parts)

    for chain, df in combined.items():
        parts.append(f"<h3>Chain: {_esc(chain)}</h3>")

        mut_cols = [c for c in df.columns if MUTATION_FREQ_RE.match(c)]
        primary = None
        if not mut_cols:
            parts.append(_note(
                "SHM frequency distribution not available: no "
                "nuc_RS_freq*/aa_R_freq* column found."))
        else:
            primary = next((c for c in mut_cols if c.startswith("nuc_RS_freq")), mut_cols[0])
            vals = _finite_numeric(df[primary])
            if vals.empty:
                parts.append(_note(
                    f"SHM frequency distribution not available: '{primary}' "
                    "has no numeric values."))
                primary = None
            else:
                fig, ax = plt.subplots(figsize=(6, 4))
                ax.hist(vals, bins=min(40, max(5, vals.nunique())), color=BLUE, edgecolor="white")
                ax.set_xlabel(primary)
                ax.set_ylabel("sequence count")
                ax.set_title(f"SHM frequency distribution ({primary})")
                ax.spines["top"].set_visible(False)
                ax.spines["right"].set_visible(False)
                fig.tight_layout()
                parts.append(_img_tag(fig, alt="SHM frequency distribution"))
                summary = pd.DataFrame([{
                    "column": primary, "n": int(len(vals)), "mean": vals.mean(),
                    "median": vals.median(), "max": vals.max(),
                }])
                parts.append(_df_to_html_table(summary))

        # isotype breakdown
        if "c_call" in df.columns and _clean_str_series(df["c_call"]).notna().any():
            iso = _clean_str_series(df["c_call"]).dropna()
            counts = iso.value_counts()
            top = counts.head(len(PALETTE) - 1)
            other = counts.iloc[len(PALETTE) - 1:].sum()
            if other > 0:
                top = pd.concat([top, pd.Series({"Other": other})])
            fig, ax = plt.subplots(figsize=(5, 3.5))
            # Truncate the tick labels: these are x-axis labels, and a
            # pathologically long c_call (thousands of chars) overflows
            # matplotlib's glyph rasterizer with a hard RuntimeError.
            ax.bar([_truncate(x) for x in top.index.astype(str)], top.values,
                   color=[PALETTE[i % len(PALETTE)] for i in range(len(top))])
            ax.set_ylabel("sequence count")
            ax.set_title("Isotype (c_call) breakdown")
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            fig.tight_layout()
            parts.append(_img_tag(fig, alt="isotype breakdown"))

            if primary is not None:
                grp = df.assign(_c_call=_clean_str_series(df["c_call"]))
                grp = grp.dropna(subset=["_c_call"])
                grp[primary] = _finite_numeric(grp[primary])
                iso_tab = grp.groupby("_c_call")[primary].agg(["count", "mean", "median"])
                iso_tab = iso_tab.reset_index().rename(columns={
                    "_c_call": "c_call", "count": "n",
                    "mean": f"mean_{primary}", "median": f"median_{primary}"})
                parts.append(_df_to_html_table(iso_tab))
        else:
            parts.append(_note("Isotype breakdown not available: no usable c_call column."))

        # clone size distribution
        if "clone_id" in df.columns and df["clone_id"].dropna().empty is False:
            sizes = df["clone_id"].dropna().value_counts()
            if sizes.empty:
                parts.append(_note("Clone size distribution not available: no usable clone_id values."))
            else:
                fig, ax = plt.subplots(figsize=(5, 3.5))
                ax.hist(sizes.values, bins=min(30, max(3, sizes.nunique())),
                         color=BLUE, edgecolor="white")
                ax.set_xlabel("clone size (sequences)")
                ax.set_ylabel("number of clones")
                ax.set_yscale("log")
                ax.set_title("Clone size distribution")
                ax.spines["top"].set_visible(False)
                ax.spines["right"].set_visible(False)
                fig.tight_layout()
                parts.append(_img_tag(fig, alt="clone size distribution"))
                clone_summary = pd.DataFrame([{
                    "n_clones": int(sizes.shape[0]),
                    "n_singletons": int((sizes == 1).sum()),
                    "singleton_fraction": round(float((sizes == 1).mean()), 3),
                    "mean_size": round(float(sizes.mean()), 2),
                    "median_size": float(sizes.median()),
                    "max_size": int(sizes.max()),
                }])
                parts.append(_df_to_html_table(clone_summary))
        else:
            parts.append(_note("Clone size distribution not available: no clone_id column."))

        parts.append(_render_baseline(df, baseline_max_rows))

    parts.append('</section>')
    return "\n".join(parts)


# ---------------------------------------------------------------------------
# page template / CSS
# ---------------------------------------------------------------------------

_CSS = """
:root { color-scheme: light dark; }
* { box-sizing: border-box; }
body {
  font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif;
  margin: 0; padding: 0; background: #f7f7f5; color: #16161a;
}
.container { max-width: 1000px; margin: 0 auto; padding: 24px 32px 48px; }
header h1 { font-size: 1.6rem; margin-bottom: 4px; }
.stats-grid { display: flex; flex-wrap: wrap; gap: 12px; margin: 16px 0 28px; }
.stat {
  background: #fff; border: 1px solid #e2e2df; border-radius: 8px;
  padding: 10px 14px; min-width: 150px;
}
.stat-label {
  font-size: 0.72rem; text-transform: uppercase; letter-spacing: 0.04em; color: #6b6b66;
}
.stat-value { font-size: 1.05rem; font-weight: 600; margin-top: 2px; word-break: break-word; }
section { margin-bottom: 36px; padding-top: 8px; border-top: 1px solid #e2e2df; }
h2 { font-size: 1.25rem; margin-top: 20px; }
h3 { font-size: 1.05rem; margin-top: 22px; color: #33332f; }
h4 { font-size: 0.95rem; margin-top: 16px; }
.table-scroll { overflow-x: auto; }
table.data-table { border-collapse: collapse; width: 100%; margin: 10px 0 18px; font-size: 0.88rem; }
table.data-table th, table.data-table td { border-bottom: 1px solid #e2e2df; padding: 5px 10px; text-align: left; }
table.data-table th { background: #efefec; font-weight: 600; }
table.data-table tr:nth-child(even) td { background: #fbfbfa; }
.note { color: #85847e; font-style: italic; font-size: 0.9rem; }
img { max-width: 100%; height: auto; margin: 8px 0 16px; display: block; }
footer { margin-top: 40px; }

@media (prefers-color-scheme: dark) {
  body { background: #17171a; color: #eaeae6; }
  .stat { background: #232327; border-color: #34343a; }
  .stat-label { color: #9a9a94; }
  table.data-table th { background: #2a2a2f; }
  table.data-table tr:nth-child(even) td { background: #1e1e22; }
  table.data-table th, table.data-table td { border-color: #34343a; }
  section { border-top-color: #34343a; }
  .note { color: #9a9a94; }
}
"""

_PAGE_TEMPLATE = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>repseq report: {run_id}</title>
<style>{css}</style>
</head>
<body>
<div class="container">
{body}
<footer><p class="note">Generated by repseq.report on {generated_at}.</p></footer>
</div>
</body>
</html>
"""


# ---------------------------------------------------------------------------
# public entry point
# ---------------------------------------------------------------------------

def build_run_report(
    run_dir: "Path | str",
    output_html: "Path | str",
    *,
    run_id: Optional[str] = None,
    baseline_max_rows: int = 3000,
    top_n_genes: int = 15,
) -> None:
    """Render a self-contained HTML summary report for one pipeline run.

    Args:
        run_dir: The run directory, i.e. ``{dataset_root}/{run_id}`` (the
            directory that contains ``data/`` and ``aux/``).
        output_html: Path to write the HTML report to. Parent directories
            are created if needed.
        run_id: Label shown in the report header. Defaults to ``run_dir.name``.
        baseline_max_rows: Cap on rows fed into BASELINe (which is roughly
            O(rows) and not free per-row) -- large combined tables are
            randomly subsampled down to this many rows for that section only;
            everything else in the report uses the full table.
        top_n_genes: Number of V/J genes shown in the gene-usage bar charts.

    Never raises on missing/partial pipeline output: any section whose
    inputs are absent, empty, or malformed is replaced with a short
    "not available" note instead.
    """
    run_dir = Path(run_dir)
    output_html = Path(output_html)
    data_dir = run_dir / "data"
    run_id = run_id or run_dir.name
    generated_at = datetime.now().strftime("%Y-%m-%d %H:%M:%S")

    funnel_df = _scan_funnel(data_dir)
    annotate_detail_df = _scan_annotate_detail(data_dir)
    mutation_detail_df = _scan_mutation_detail(data_dir)
    combined = _load_combined_mutation(data_dir)

    n_subjects: Optional[int] = None
    n_samples: Optional[int] = None
    if combined:
        subj_ids: set = set()
        sample_ids: set = set()
        for df in combined.values():
            if "subject_id" in df.columns:
                subj_ids.update(df["subject_id"].dropna().unique().tolist())
            if "sample_id" in df.columns:
                sample_ids.update(df["sample_id"].dropna().unique().tolist())
        n_subjects = len(subj_ids) or None
        n_samples = len(sample_ids) or None
    elif annotate_detail_df is not None:
        n_samples = int(annotate_detail_df["sample_id"].nunique())

    sections = [
        _render_header(run_id, run_dir, generated_at, n_subjects, n_samples, combined),
        _render_funnel_section(funnel_df, annotate_detail_df, mutation_detail_df),
        _render_repertoire_section(combined, top_n_genes),
        _render_shm_section(combined, baseline_max_rows),
    ]

    html = _PAGE_TEMPLATE.format(
        run_id=_esc(run_id),
        css=_CSS,
        body="\n".join(sections),
        generated_at=_esc(generated_at),
    )
    output_html.parent.mkdir(parents=True, exist_ok=True)
    output_html.write_text(html, encoding="utf-8")
    log.info("wrote report (%d bytes) -> %s", len(html.encode("utf-8")), output_html)
