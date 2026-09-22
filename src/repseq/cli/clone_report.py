"""Figures and sharing tables for one subject's finished clone table.

Runs after combine_mutation, on `mu_freq_heavy_<subject>.tsv` (or the combined
CSV), and writes, per subject:

  <S>_by_sample[_labeled].{png,eps}     honeycomb, tissue/cell-type coloured
  <S>_by_antigen[_labeled].{png,eps}    honeycomb, mAb binding coloured
  <S>_circos_<tissue>.{png,eps}         clone sharing between compartments
  <S>_clone_overlap_matrix.csv          compartment x compartment, both directions
  <S>_clone_overlap_summary.csv         one row per pair, tidy

Every figure is written in each requested format rather than converted after
the fact: a PNG upscaled to print and an EPS rasterised from one are both
worse than asking matplotlib for the format you want.

Scopes decide which clones the honeycombs draw when a mAb panel is present:
"characterized" keeps only clones whose own mAb has a binding call, "all_mab"
keeps every clone containing one of this subject's antibodies and shows the
un-assayed ones as their own category. With no panel, honeycombs are skipped --
drawing the whole repertoire produces a figure nobody can read.
"""
from __future__ import annotations

import argparse
import logging
import re
import subprocess
import sys
from itertools import combinations
from pathlib import Path

import pandas as pd

log = logging.getLogger(__name__)

# Compartments and tissues are read off the data, not fixed here: this
# pipeline's own samples are GC/MBC/PC in adenoid/tonsil, but nothing in the
# sharing maths cares -- combinations() handles any number of compartments,
# and a hardcoded list silently produces an all-zero table for a dataset that
# uses different names, which is worse than producing nothing.
CELL_COLOR = {"GC": "#2E6F8E", "MBC": "#C1666B", "PC": "#4A7856"}
# Used in name order for compartments CELL_COLOR does not know.
FALLBACK_COLORS = ["#7B6CA8", "#E07A3F", "#3FA796", "#B3364B", "#4A7856", "#7A8B99"]


SCOPES = {"characterized", "all_mab"}

PAIR_COLUMNS = [
    "subject", "tissue", "pair", "set_A", "set_B", "n_A", "n_B", "n_shared",
    "pct_A_shared", "pct_B_shared", "jaccard_pct", "pct_of_min", "n_shared_mab",
]


def compartments_of(df: pd.DataFrame) -> list[str]:
    """Cell types present, ordered so known ones keep their canonical order."""
    seen = set(df["cell_type"].dropna().astype(str))
    known = [c for c in CELL_COLOR if c in seen]
    return known + sorted(seen - set(known))


def colors_for(cells) -> dict[str, str]:
    out, spare = {}, iter(FALLBACK_COLORS)
    for c in cells:
        out[c] = CELL_COLOR.get(c) or next(spare, "#888888")
    return out
# The panel's own decision codes. "Unpurified" is not a negative result and
# not an untested one either: the antibody was never purified, so it could not
# be put in front of an antigen at all. Naming it that, rather than "untested",
# keeps it from being read as evidence about binding.
DECISION_LABEL = {
    "S": "SARS-CoV-2",
    "F": "influenza HA",
    "R": "RSV",
    "P": "S. Pneumoniae",
    "N": "non-binder",
    "U": "Unpurified",
}
ANTIGEN_COLOR = {
    "SARS-CoV-2": "#E63946", "influenza HA": "#1D7A9C", "RSV": "#7B2D8E",
    "S. Pneumoniae": "#F0A400", "Unpurified": "#7A8B99", "repertoire": "#C9CFCB",
}
ANTIGEN_ORDER = ["SARS-CoV-2", "influenza HA", "RSV", "S. Pneumoniae",
                 "Unpurified", "repertoire"]
# A non-binder is a real, informative result, but it colours as repertoire:
# the figure's colour channel is "what this clone binds", and a tested
# antibody that binds nothing has no antigen to show.
DECISION_TO_LABEL = {
    "": "repertoire", "N": "repertoire", "U": "repertoire",
    "P": "S. Pneumoniae", "S": "SARS-CoV-2", "F": "influenza HA", "R": "RSV",
}
# Link colour per compartment pair, in the definition syntax
# bcr_clonal_overlap_circos_v2.R uses.
OVERLAP_COLOR = "GC@PC=#E07A3F,GC@MBC=#7B6CA8,MBC@PC=#3FA796"


def parse_args(argv=None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-i", "--input", required=True,
                   help="Clone table: combine_mutation's per-subject TSV or combined CSV.")
    p.add_argument("-o", "--outdir", required=True, help="Directory to write into.")
    p.add_argument("--subject", default=None,
                   help="Subject id; default: the table's single subject_id value.")
    p.add_argument("--mab-decision", default=None,
                   help="TSV with sequence_id and mab_decision (S/F/R/P/N/U). Without "
                        "it the honeycombs are skipped and circos draws no highlight.")
    p.add_argument("--scopes", default="characterized,all_mab",
                   choices=None,
                   help="Comma-separated honeycomb scopes: characterized, all_mab.")
    p.add_argument("--formats", default="png,svg",
                   help="Comma-separated image formats, e.g. 'png,svg'. The vector one "
                        "is drawn separately, not converted from the raster. 'eps' is "
                        "accepted for the honeycombs (solid fills, no transparency to "
                        "lose) but is silently upgraded to svg for circos, whose ribbons "
                        "are alpha-blended and which PostScript would flatten into one "
                        "opaque mass.")
    p.add_argument("--circos-split", default="tissue", choices=("tissue", "none"),
                   help="'tissue' (default) draws one circos per tissue; sharing within "
                        "an organ and between organs are different questions, and in a "
                        "combined plot the denser within-organ ribbons cover the others. "
                        "'none' draws every sample in one circle.")
    p.add_argument("--span-mode", default="r", choices=("r", "unit"),
                   help="Passed through to repseq.cli.circos.")
    p.add_argument("--no-circos", action="store_true")
    p.add_argument("--no-honeycomb", action="store_true")
    p.add_argument("--dpi", type=int, default=300)
    p.add_argument("--copy-table", action="store_true",
                   help="Also place the clone table next to the figures, zipped. The "
                        "CSV runs to a few hundred MB and compresses ~13x, and pandas "
                        "reads a single-entry zip directly, so the uncompressed copy "
                        "buys nothing.")
    return p.parse_args(argv)


def read_table(path: Path) -> pd.DataFrame:
    # ".zip" reads straight through to the single CSV inside it.
    sep = "\t" if path.suffix.lower() in (".tsv", ".txt") else ","
    return pd.read_csv(path, sep=sep, dtype=str, low_memory=False)


def write_zipped_csv(df: pd.DataFrame, path: Path) -> None:
    """Write df as `<stem>.csv` inside `<stem>.zip`.

    One entry, named as if it were the plain file, so the zip is a drop-in for
    the CSV: pandas.read_csv() opens it as-is and unzipping gives the expected
    name back.
    """
    import zipfile

    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
        z.writestr(f"{path.stem}.csv", df.to_csv(index=False))


def overlap_tables(df: pd.DataFrame, subject: str, outdir: Path) -> pd.DataFrame:
    """Directional clone sharing between compartments, per tissue.

    Both directions live on one row: "% of GC clones also in MBC" and its
    reverse divide the same shared count by different denominators, and the
    compartments differ in size several-fold, so one number alone does not say
    where the sharing sits. jaccard and pct_of_min -- the two symmetric
    indices plotDbOverlap offers -- are what to quote when comparing one PAIR
    against another, since a directional percentage rewards whichever
    compartment happens to be small.
    """
    mab_clones = set(df.loc[df["seq_type"].eq("mAb"), "clone_id"])
    rep = df[~df["seq_type"].eq("mAb")]
    cells = compartments_of(rep)

    def pct(num, den):
        return round(100 * num / den, 2) if den else None

    # How many OTHER compartments a clone reaches, counted per clone, rather
    # than read off the all-compartment intersection. With three compartments
    # "in both others" and "in the intersection of all three" are the same
    # number, which is why the intersection shortcut looked right; with four
    # they are not, and the breakdown stopped summing to n_clones. Counting
    # memberships is exact for any number of compartments.
    pair_rows, matrix_rows = [], []
    for tissue, td in rep.groupby("tissue"):
        sets = {c: set(td.loc[td["cell_type"].eq(c), "clone_id"]) for c in cells}

        for a, b in combinations(cells, 2):
            A, B, sh = sets[a], sets[b], sets[a] & sets[b]
            pair_rows.append({
                "subject": subject, "tissue": tissue, "pair": f"{a}-{b}",
                "set_A": a, "set_B": b, "n_A": len(A), "n_B": len(B),
                "n_shared": len(sh),
                # Both directions on one row: the same shared count over two
                # different denominators, and the compartments differ in size
                # several-fold, so one number alone does not say where the
                # sharing sits.
                "pct_A_shared": pct(len(sh), len(A)),
                "pct_B_shared": pct(len(sh), len(B)),
                # Symmetric indices, for comparing one PAIR against another --
                # a directional percentage rewards whichever compartment
                # happens to be small.
                "jaccard_pct": pct(len(sh), len(A | B)),
                "pct_of_min": pct(len(sh), min(len(A), len(B))) if A and B else None,
                "n_shared_mab": len(sh & mab_clones),
            })

        # plotDbOverlap's layout -- row is the denominator, so the GC row
        # reads "of GC's clones, this many / this % are also in X" -- but with
        # the count and the percentage in SEPARATE columns rather than one
        # "n (pct%)" cell. Every value stays a number that way: the packed
        # form has to be parsed before it can be sorted, plotted or compared,
        # and its rounding is baked in.
        for c in cells:
            own = sets[c]
            n = len(own)
            row = {"tissue": tissue, "of_compartment": c, "n_clones": n}
            for other in cells:
                if other == c:
                    # Filled in, not left blank: a compartment shares all of
                    # its clones with itself, and a blank makes the row need
                    # reading around.
                    row[f"{other}_shared"] = n
                    row[f"{other}_pct"] = 100.00
                else:
                    sh = len(own & sets[other])
                    row[f"{other}_shared"] = sh
                    row[f"{other}_pct"] = pct(sh, n)
            # The <X>_shared columns each count the clones that are in a third
            # compartment too, so they overlap each other and cannot be added
            # up. This breakdown is disjoint and sums to n_clones.
            reach = [sum(1 for o in cells if o != c and cl in sets[o]) for cl in own]
            for k in range(len(cells)):
                key = "only_this" if k == 0 else f"with_{k}_other" + ("s" if k > 1 else "")
                val = sum(1 for r in reach if r == k)
                row[f"n_{key}"] = val
                row[f"pct_{key}"] = pct(val, n)
            matrix_rows.append(row)

    # Columns declared, not inferred from the rows: with a single compartment
    # there are no pairs, and a DataFrame built from an empty list writes a
    # zero-byte file that every CSV reader then refuses ("No columns to
    # parse") rather than reading as "no pairs".
    tidy = pd.DataFrame(pair_rows, columns=PAIR_COLUMNS)
    tidy.to_csv(outdir / f"{subject}_clone_overlap_summary.csv", index=False)
    # Written even for a single compartment, where there are no pairs at all:
    # the per-compartment totals are still the answer to "what is in here",
    # and deriving this table from the pair rows used to make an empty frame
    # and a KeyError instead.
    if matrix_rows:
        pd.DataFrame(matrix_rows).to_csv(
            outdir / f"{subject}_clone_overlap_matrix.csv", index=False,
            float_format="%.2f")
    log.info("[clone_report] overlap tables (%d compartment(s)) -> %s",
             len(cells), outdir)
    return tidy


def draw_honeycombs(df: pd.DataFrame, subject: str, scope: str, outdir: Path,
                    formats, dpi: int, cell_color: dict | None = None) -> int:
    """One honeycomb set for one scope. Returns the number of clones drawn."""
    from repseq.clone_info import summarize_clone
    from repseq.honeycomb import counts_to_dict, pack_clones, plot_honeycomb

    is_mab_row = df["seq_type"].eq("mAb")
    selected = is_mab_row & (df["mab_decision"].ne("U") if scope == "characterized" else True)
    clones = set(df.loc[selected, "clone_id"])
    if not clones:
        log.warning("[clone_report] %s [%s]: no clones to draw", subject, scope)
        return 0
    hc = df[df["clone_id"].isin(clones)].copy()
    is_mab = hc["seq_type"].eq("mAb")

    hc["sample_category"] = (hc["tissue"].str.strip().str.capitalize()
                             + " " + hc["cell_type"].str.strip())
    if hc["sample_category"].isna().any():
        raise SystemExit(f"{subject}: rows lack tissue/cell_type")
    labels = dict(DECISION_TO_LABEL)
    if scope == "all_mab":
        # These clones are on the plot only because of an unpurified mAb, so
        # folding U into the grey repertoire would leave them looking like
        # plain repertoire with no visible reason for being drawn.
        labels["U"] = "Unpurified"
    hc["antigen_category"] = "repertoire"
    mapped = hc.loc[is_mab, "mab_decision"].map(labels)
    if mapped.isna().any():
        # .map() yields NaN for a code the table does not know, and NaN then
        # renders as an unknown-category grey almost identical to repertoire:
        # the antibody the figure exists to show disappears into it, silently.
        bad = sorted(set(hc.loc[is_mab & mapped.isna(), "mab_decision"]))
        raise SystemExit(
            f"{subject}: mab_decision value(s) {bad} are not one of "
            f"{sorted(DECISION_LABEL)}. Fix the decision table -- an unmapped "
            f"code would be drawn as ordinary repertoire.")
    hc.loc[is_mab, "antigen_category"] = mapped

    # Tissue is the fill/outline axis and cell type the colour axis, both read
    # off the data. The first tissue in name order stays solid and the rest are
    # outlined -- with adenoid/tonsil that is the existing key, and with any
    # other pair it still separates them.
    # Palette passed in, not derived here. It used to come from `hc` -- the
    # mAb-containing clones -- while circos derived its own from every
    # repertoire row, and FALLBACK_COLORS is consumed in name order, so a
    # compartment absent from one frame shifted every later colour. The two
    # figures are meant to be read side by side and the same colour meant a
    # different compartment in each.
    cells = compartments_of(hc)
    cell_color = cell_color or colors_for(cells)
    tissues = sorted(hc["tissue"].dropna().str.strip().str.capitalize().unique())
    sample_order = [f"{t} {c}" for t in tissues for c in cells]
    sample_color = {f"{t} {c}": cell_color[c] for t in tissues for c in cells}
    hollow = {f"{t} {c}" for t in tissues[1:] for c in cells}
    antigen_order = [a for a in ANTIGEN_ORDER
                     if a != "Unpurified" or scope == "all_mab"]
    highlight = {a for a in antigen_order if a != "repertoire"}

    def counts(col, order):
        summary = summarize_clone(hc, col_clone="clone_id", col_vec=[col],
                                  order_by_size="decreasing")
        for c in order:
            summary[c] = summary.get(c, 0)
        return counts_to_dict(summary, order)[["clone_id", "color_counts"]]

    sample_counts = counts("sample_category", sample_order)
    layout_base = summarize_clone(hc, col_clone="clone_id",
                                  col_vec=["sample_category"],
                                  order_by_size="decreasing").merge(sample_counts, on="clone_id")
    layout = pack_clones(layout_base, gap=0.9)[["gx", "gy", "r", "clone_size", "clone_id"]]
    # Every clone_id here already starts with "SUBJECT@" -- redundant on a
    # single subject's plot, and most of why the labels ran long.
    layout["clone_label"] = layout["clone_id"].str.replace(f"{subject}@", "", regex=False)

    views = [("by_sample", layout.merge(sample_counts, on="clone_id"),
              sample_color, hollow, None),
             ("by_antigen", layout.merge(counts("antigen_category", antigen_order), on="clone_id"),
              ANTIGEN_COLOR, None, highlight)]
    outdir.mkdir(parents=True, exist_ok=True)
    for view, lay, cmap, hol, hi in views:
        for labeled in (False, True):
            for ext in formats:
                kw = dict(cell_scale=0.8, legend=True, show_title=False, dpi=dpi,
                          save_path=str(outdir / f"{subject}_{view}"
                                        f"{'_labeled' if labeled else ''}.{ext}"))
                if hol:
                    kw.update(hollow_categories=hol, hollow_edge_width=1.65)
                if hi:
                    kw.update(highlight_categories=hi, highlight_scale=1.0,
                              highlight_edge_color="black", highlight_edge_width=0.0)
                if labeled:
                    kw.update(col_label="clone_label", label_fontsize=5.5)
                plot_honeycomb(lay, cmap, **kw)
    log.info("[clone_report] %s [%s]: %d clones, %d rows -> %s",
             subject, scope, len(clones), len(hc), outdir)
    return len(clones)


def draw_circos(df: pd.DataFrame, subject: str, outdir: Path, formats,
                split: str, span_mode: str, dpi: int,
                cell_color: dict | None = None) -> None:
    mab_clones = set(df.loc[df["seq_type"].eq("mAb"), "clone_id"])
    rep = df[~df["seq_type"].eq("mAb")].copy()
    missing = rep["tissue"].isna() | rep["cell_type"].isna()
    if missing.any():
        # The honeycomb path guards this and says so; circos used to build a
        # NaN sample name and die comparing str to float several lines later,
        # or -- for a missing tissue -- drop the rows from groupby with no
        # message at all.
        raise SystemExit(
            f"{subject}: {int(missing.sum())} row(s) lack tissue or cell_type, "
            f"which circos needs to name a sector")
    rep["sample"] = rep["tissue"].str[:2].str.capitalize() + "_" + rep["cell_type"]
    rep["has_mab"] = rep["clone_id"].isin(mab_clones)

    cell_color = cell_color or colors_for(compartments_of(rep))
    solid_tissue = sorted(rep["tissue"].dropna().astype(str).unique())[:1]
    groups = ([(t, g) for t, g in rep.groupby("tissue")] if split == "tissue"
              else [("all", rep)])
    for tissue, g in groups:
        names = sorted(g["sample"].unique())
        if len(names) < 2:
            log.warning("[clone_report] circos %s: <2 compartments, skipped", tissue)
            continue
        tsv = outdir / f"{subject}_circos_input_{tissue}.tsv"
        g[["clone_id", "sample", "has_mab"]].to_csv(tsv, sep="\t", index=False)
        # Cell-type colour and the Tonsil-hollow rule are kept identical to
        # the honeycombs so the two can be read side by side. Only this
        # tissue's sectors go in the map: the legend groups by colour, and
        # leaving the other organ in would name a sector that is not drawn.
        fill = ",".join(f"{n}={cell_color[n.split('_')[-1]]}" for n in names)
        # Raster once, then ONE vector copy -- not one circos run per
        # requested format. EPS was being asked for as a primary output, and
        # PostScript cannot carry the ribbons' alpha, so that copy came out a
        # solid blob. The honeycombs keep EPS because they have no alpha.
        rasters = [f for f in formats if f not in ("eps", "pdf", "svg")] or ["png"]
        # Whichever vector format was asked for, except eps -- PostScript
        # cannot carry the ribbons' alpha, so that copy would be a solid blob.
        asked = [f for f in formats if f in ("svg", "pdf", "eps")]
        vector = "none" if not asked else ("svg" if asked[0] == "eps" else asked[0])
        for ext in rasters:
            out = outdir / f"{subject}_circos_{tissue}.{ext}"
            cmd = [sys.executable, "-m", "repseq.cli.circos",
                   "-i", str(tsv), "-o", str(out),
                   "--clone-col", "clone_id", "--sector-col", "sample",
                   "--highlight-col", "has_mab", "--highlight-color", "#B3364B",
                   "--sector-fill", fill,
                   "--sector-type", ",".join(f"{n}={n.split('_')[-1]}" for n in names),
                   "--overlap-color", OVERLAP_COLOR,
                   "--span-mode", span_mode, "--link-alpha", "0.25",
                   # One vector copy per tissue, written by the last format in
                   # the loop -- and PDF, not EPS: the ribbons are
                   # alpha-blended and PostScript flattens them to opaque, so
                   # an EPS circos is a solid blob where the PNG shows
                   # hundreds of readable chords. The honeycombs have no
                   # alpha, so they keep EPS.
                   "--vector-format", vector if ext == rasters[-1] else "none",
                   "--dpi", str(dpi),
                   "--title", f"{subject}  {tissue}"]
            # Same key as the honeycomb: the first tissue solid, the rest
            # outlined, so the two figures can be read side by side.
            if split == "tissue" and tissue not in solid_tissue:
                cmd += ["--sector-hollow", ",".join(names)]
            subprocess.run(cmd, check=True)
        log.info("[clone_report] circos %s: %d compartments, %d sequences",
                 tissue, len(names), len(g))


def main(argv=None) -> None:
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    args = parse_args(argv)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    formats = [f.strip().lstrip(".") for f in args.formats.split(",") if f.strip()]
    scopes = [x.strip() for x in args.scopes.split(",") if x.strip()]
    # Checked, not trusted: an unrecognised scope used to select the all_mab
    # clone set (anything != "characterized" did) while the "Unpurified"
    # relabel stayed gated on the exact string "all_mab", so a typo drew every
    # panel antibody and coloured the unpurified ones as plain grey
    # repertoire -- a figure that reads as a finding and exits 0.
    unknown = [x for x in scopes if x not in SCOPES]
    if unknown:
        raise SystemExit(
            f"clone_report: unknown --scopes value(s) {unknown}; "
            f"expected any of {sorted(SCOPES)}")

    df = read_table(Path(args.input))
    subject = args.subject or str(df["subject_id"].dropna().iloc[0])
    # combine_mutation pools every subject into one table, so a report that
    # did not filter would mix donors -- and clone_id is namespaced per
    # subject, which hides the mixing rather than making it visible.
    #
    # subject_id is also the ONLY thing that decides whose antibody a mAb row
    # is. It is declared in the samplesheet alongside tissue and cell_type and
    # carried through to here, so there is nothing to infer from sequence_id
    # naming: a mAb row in this subject's table belongs to this subject by
    # declaration. A run pointed at a pooled panel is a samplesheet error, and
    # one that has to be fixed before clustering -- dropping rows at report
    # time cannot undo clone calls that already merged two donors' sequences.
    if "subject_id" in df.columns:
        df = df[df["subject_id"].astype(str).eq(subject)]
        if df.empty:
            raise SystemExit(f"clone_report: no rows with subject_id == {subject!r}")
    for col in ("clone_id", "tissue", "cell_type", "seq_type", "sequence_id"):
        if col not in df.columns:
            raise SystemExit(
                f"clone_report: input is missing {col!r}. tissue/cell_type/seq_type "
                f"come from the samplesheet -- a table built before they were carried "
                f"through cannot be reported on.")

    # Only the honeycombs read mab_decision; circos and the overlap tables key
    # on seq_type and clone membership. Validating it unconditionally aborted
    # runs that asked for neither.
    will_use_decisions = not args.no_honeycomb
    if args.mab_decision:
        dec = pd.read_csv(args.mab_decision, sep="\t", dtype=str)
        mapped = df["sequence_id"].map(dict(zip(dec["sequence_id"], dec["mab_decision"])))
        is_mab = df["seq_type"].eq("mAb")
        matched = int(mapped[is_mab].notna().sum())
        if will_use_decisions and is_mab.any() and matched == 0:
            # .fillna("U") cannot tell "not in the panel file" from
            # "unpurified", so pointing at the wrong panel version rendered
            # every antibody as grey Unpurified -- which reads as a real
            # result -- and exited 0.
            raise SystemExit(
                f"{subject}: none of the {int(is_mab.sum())} mAb sequence_ids "
                f"appear in {args.mab_decision}. That is the wrong decision "
                f"table for this panel; every antibody would be drawn as "
                f"'Unpurified'.")
        if will_use_decisions and is_mab.any() and matched < int(is_mab.sum()):
            log.warning("[clone_report] %s: %d of %d mAb rows have no decision "
                        "entry; drawn as Unpurified",
                        subject, int(is_mab.sum()) - matched, int(is_mab.sum()))
        df["mab_decision"] = mapped.fillna("U")
    else:
        df["mab_decision"] = "U"

    if args.copy_table:
        write_zipped_csv(df.drop(columns=["mab_decision"]),
                         outdir / f"{subject}_mutation.zip")
        log.info("[clone_report] clone table -> %s_mutation.zip", subject)

    # One palette for the whole report, built from every repertoire row, so
    # the honeycombs and the circos agree.
    # Over the WHOLE table, not just repertoire rows: the honeycombs draw mAb
    # rows too, and a compartment that appears only there (a panel declared
    # with its own cell_type) was missing from the palette, so building the
    # colour map raised a bare KeyError.
    palette = colors_for(compartments_of(df))

    overlap_tables(df, subject, outdir)

    has_panel = df["seq_type"].eq("mAb").any()
    if not args.no_honeycomb:
        if not has_panel:
            log.info("[clone_report] no mAb rows; skipping honeycombs")
        else:
            for scope in scopes:
                draw_honeycombs(df, subject, scope, outdir / scope, formats,
                                args.dpi, cell_color=palette)
    if not args.no_circos:
        draw_circos(df, subject, outdir, formats, args.circos_split,
                    args.span_mode, args.dpi, cell_color=palette)
    log.info("[clone_report] done -> %s", outdir)


if __name__ == "__main__":
    main()
