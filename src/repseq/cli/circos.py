#!/usr/bin/env python3
from __future__ import annotations

import argparse
import itertools
from pathlib import Path

import pandas as pd

from repseq.utils import read_airr_table


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Create a circos-style overlap plot from clone/sector data.")
    p.add_argument("-i", "--input", required=True, help="Input AIRR table (.tsv or .csv).")
    p.add_argument("-o", "--output", required=True, help="Output image path (e.g. png).")
    p.add_argument("--clone-col", default="clone_id", help="Column that identifies clone/group IDs.")
    p.add_argument("--sector-col", default="compartment", help="Column that defines sectors.")
    p.add_argument("--min-link-weight", type=int, default=1,
                    help="Hide a clone's link between two sectors if its combined sequence "
                         "count across both (the chord's total span) is below this.")
    p.add_argument("--space-deg", type=float, default=3.0, help="Gap between sectors in degree.")
    p.add_argument("--title", default="Clonal Overlap Circos", help="Figure title.")
    p.add_argument("--highlight-col", default=None,
                    help="Optional column marking rows to highlight (e.g. a boolean "
                         "has_mab column). A clone counts as highlighted if ANY of its "
                         "rows have a truthy value here; links for such clones are drawn "
                         "in --highlight-color instead of the default, on top of the rest.")
    p.add_argument("--highlight-color", default="#B3364B",
                    help="Base color for highlighted links (default: a crimson red).")
    p.add_argument("--link-alpha", type=float, default=0.1,
                    help="Opacity of normal (non-highlighted) links, 0-1 (default 0.1). "
                         "Lower than pycirclize's usual default (0.5) because with many "
                         "overlapping chords a higher opacity reads as a solid blob "
                         "rather than individual links. Highlighted links (--highlight-col) "
                         "always draw full-strength regardless of this.")
    p.add_argument("--sector-fill", default=None,
                    help="Comma-separated name=color pairs for sector track fill, "
                         "e.g. 'Ad_GC=#A9C23F,To_GC=#A9C23F'. Sectors not listed keep "
                         "the default neutral fill.")
    p.add_argument("--dpi", type=int, default=400, help="Raster resolution for the main output.")
    p.add_argument("--vector-format", default="svg",
                    choices=("svg", "pdf", "eps", "none"),
                    help="Vector sibling written next to --output, for figure-ready use. "
                         "SVG by default; PDF is equivalent. NOT eps: PostScript has no "
                         "transparency, so the alpha-blended ribbons are flattened to "
                         "opaque and hundreds of individually readable chords become one "
                         "solid blob -- the exact thing --link-alpha exists to prevent. "
                         "'none' skips it.")
    p.add_argument("--no-eps", action="store_true",
                    help="Deprecated alias for --vector-format none.")
    p.add_argument("--sector-hollow", default=None,
                    help="Comma-separated sector names to draw as an outline in their "
                         "--sector-fill color instead of solid fill (fc=none, colored "
                         "edge) -- e.g. list the Tonsil sectors to pair with 'Adenoid "
                         "filled / Tonsil hollow' the way the honeycomb plots do.")
    p.add_argument("--sector-type", default=None,
                    help="Comma-separated name=type pairs grouping sectors into "
                         "compartment 'types', e.g. 'Ad_GC=GC,To_GC=GC'. Types are what "
                         "--overlap-color's definitions are written in. A sector not "
                         "listed is its own type.")
    p.add_argument("--overlap-color", default=None,
                    help="Comma-separated definition=color pairs colouring links by which "
                         "compartments they connect, e.g. 'GC@PC=#E63946,GC@MBC=#F0A400'. "
                         "A definition is sector types sorted and joined by '@'. Links "
                         "matching no definition keep the default link colour; mAb links "
                         "(--highlight-col) always keep --highlight-color.")
    p.add_argument("--overlap-scope", choices=("pair", "clone"), default="pair",
                    help="What a link's overlap definition describes. 'pair' (default, and "
                         "what bcr_clonal_overlap_circos_v2.R does) uses the two sector "
                         "types the link connects, so a GC-PC ribbon is 'GC@PC' whether or "
                         "not the clone is also in MBC -- the R version notes it cannot "
                         "colour 3-way overlap. 'clone' uses every type the clone spans, "
                         "so that same ribbon is 'GC@MBC@PC' when the clone is in all "
                         "three, which is the distinction the Venn tables draw.")
    p.add_argument("--span-mode", choices=("r", "unit"), default="r",
                    help="How wide a clone's span is on each arc. 'r' (default) reproduces "
                         "bcr_clonal_overlap_circos_v2.R: sequence k sits AT position k, so "
                         "an n-sequence span is n-1 wide and a single sequence is a "
                         "zero-width (invisible) ribbon. 'unit' gives each sequence one "
                         "unit of arc, so an n-sequence span is n wide and a single "
                         "sequence still draws.")
    return p.parse_args()


_TRUTHY = {"true", "1", "yes", "y", "t"}


def _any_truthy(values) -> bool:
    """Does any value in this column mean "yes"?

    Numbers have to be tested as numbers. A 0/1 column with a single missing
    value anywhere makes pandas read the whole column as float64, so 1 arrives
    here as the string "1.0" -- not in _TRUTHY -- and every highlighted ribbon
    silently loses its colour while the figure still looks plausible.
    """
    numeric = pd.to_numeric(values, errors="coerce")
    if numeric.notna().any():
        return bool((numeric.fillna(0) != 0).any())
    return bool(values.astype(str).str.strip().str.lower().isin(_TRUTHY).any())


def layout_sectors(
    df: pd.DataFrame, clone_col: str, sector_col: str, shared_clones: set,
    highlighted_clones: set, span_mode: str = "r",
) -> tuple[dict[str, float], dict[tuple[str, object], tuple[float, float]],
           dict[tuple[str, object], int]]:
    """Assign each sequence a position on its sector's arc, one unit per sequence.

    Ported from circos_clonal_overlap_v2 (c2b2/bcr_clonal_overlap_circos_v2.R):
    within a sector, sequences whose clone doesn't overlap any other sector are
    placed first (they get no link), followed by sequences of shared clones
    grouped contiguously by clone_id -- highlighted (e.g. mAb) clones grouped
    last, as their own contiguous block, so highlighted links cluster at one
    end of the arc instead of scattering wherever the other sorting would put
    them. Returns (sector sizes, {(sector, clone_id): (start, end)}) for every
    shared clone's contiguous span within each sector it touches.

    span_mode decides how wide that span is:

      "r"     sequence k sits AT position k, the way the R version's
              circos.initialize(xlim=c(1, nrow)) plus
              rg = c(idx[1], idx[length(idx)]) does. An n-sequence span is
              n-1 wide, so a single shared sequence gives c(idx, idx) -- a
              zero-width, invisible ribbon.
      "unit"  each sequence OWNS one unit of arc, so an n-sequence span is n
              wide and a lone shared sequence still draws a thin ribbon.

    Arc length is the sector's sequence count either way; the modes differ
    only in where a span's endpoints fall inside it.

    The third return value is each span's SEQUENCE COUNT, which is not
    recoverable from the width once span_mode is in play (n vs n-1) and is
    what --min-link-weight has to be compared against -- see main().
    """
    sizes: dict[str, float] = {}
    positions: dict[tuple[str, object], tuple[float, float]] = {}
    counts: dict[tuple[str, object], int] = {}
    for name, sub in df.groupby(sector_col):
        name = str(name)
        is_shared = sub[clone_col].isin(shared_clones)
        is_hl = sub[clone_col].isin(highlighted_clones)
        no_overlap_n = int((~is_shared).sum())
        normal_shared = sub[is_shared & ~is_hl].sort_values(clone_col)
        hl_shared = sub[is_shared & is_hl].sort_values(clone_col)

        sizes[name] = max(no_overlap_n + len(normal_shared) + len(hl_shared), 1)

        cursor = float(no_overlap_n)
        for block in (normal_shared, hl_shared):
            for clone_id, grp in block.groupby(clone_col, sort=False):
                start = cursor
                cursor += len(grp)
                # "r": endpoints are the first and last sequence's positions,
                # start+1 .. start+len, so the span is len-1 wide.
                # "unit": the half-open [start, start+len), one unit each.
                positions[(name, clone_id)] = (
                    (start + 1.0, cursor) if span_mode == "r" else (start, cursor)
                )
                counts[(name, clone_id)] = len(grp)
    return sizes, positions, counts


def parse_map(spec: str | None) -> dict[str, str]:
    """Parse a 'key=value,key=value' option into a dict."""
    out: dict[str, str] = {}
    for pair in (spec or "").split(","):
        key, _, val = pair.partition("=")
        if key.strip() and val.strip():
            out[key.strip()] = val.strip()
    return out


def overlap_def(types, dedup: bool = False) -> str:
    """An overlap definition: the sector types, sorted and '@'-joined.

    R writes ``paste(sort(c(i_sect_type, j_sect_type)), collapse="@")`` with no
    dedup, so a link between two sectors of the SAME type is "GC@GC" there --
    a supported, reachable configuration, and in this project the obvious one
    (Ad_GC <-> To_GC is cross-tissue sharing of the same compartment).
    Deduplicating turned that into plain "GC", so an --overlap-color vector
    copied from R matched nothing and the ribbons quietly took the default
    colour.

    dedup is for --overlap-scope clone, where the types are everything one
    clone spans and a repeat carries no information.
    """
    vals = sorted(set(types)) if dedup else sorted(types)
    return "@".join(vals)


def lookup_overlap(overlap_color: dict, types, dedup: bool = False):
    """(colour, matched key) for these sector types, accepting both spellings."""
    for key in (overlap_def(types, dedup), overlap_def(types, not dedup)):
        if key in overlap_color:
            return overlap_color[key], key
    return None, overlap_def(types, dedup)


def main() -> None:
    # pycirclize is an optional extra; import here so `--help` works without it
    # and so a missing install produces an actionable message.
    from matplotlib.colors import to_rgba

    try:
        from pycirclize import Circos
    except ImportError as exc:  # pragma: no cover - depends on the environment
        raise SystemExit(
            "pycirclize is required for repseq-circos. Install with: "
            "pip install 'repseq[viz]'  (or: pip install pycirclize)"
        ) from exc

    args = parse_args()
    if not (0.0 <= args.link_alpha <= 1.0):
        raise SystemExit(f"--link-alpha must be in [0, 1]; got {args.link_alpha}")
    input_path = Path(args.input)
    output_path = Path(args.output)
    # Every pipeline stage writes TSV; only the combined mutation table is CSV.
    # A hardcoded read_csv turned each of the former into a one-column frame.
    df = read_airr_table(input_path)

    want_cols = [args.clone_col, args.sector_col]
    if args.highlight_col:
        want_cols.append(args.highlight_col)
    missing = [col for col in want_cols if col not in df.columns]
    if missing:
        raise SystemExit(f"Missing columns in {input_path}: {', '.join(missing)}")

    df = df[want_cols].dropna(subset=[args.clone_col, args.sector_col])
    if df.empty:
        raise SystemExit("No valid rows after dropping NA values.")

    # A clone's sector span and highlighted status, computed once up front --
    # a clone is "shared" if it has sequences in >=2 sectors, and
    # "highlighted" if any of its rows are truthy in --highlight-col (e.g. it
    # also contains an mAb sequence).
    clone_sectors = df.groupby(args.clone_col)[args.sector_col].apply(lambda s: set(map(str, s)))
    shared_clones = set(clone_sectors[clone_sectors.apply(len) >= 2].index)
    if args.highlight_col:
        clone_hl = df.groupby(args.clone_col)[args.highlight_col].apply(_any_truthy)
        highlighted_clones = set(clone_hl[clone_hl].index) & shared_clones
    else:
        highlighted_clones = set()

    # Sector size == its total sequence count, and each sequence occupies
    # exactly one unit of arc -- the arc literally *is* clone size, the same
    # unit every link below is measured in. Sequences whose clone doesn't
    # overlap another sector get no link and simply sit in their own portion
    # of the arc.
    sector_names = sorted(map(str, df[args.sector_col].unique()))
    sizes, positions, span_counts = layout_sectors(
        df, args.clone_col, args.sector_col, shared_clones, highlighted_clones,
        args.span_mode)

    circos = Circos(sectors=sizes, space=args.space_deg)

    sector_fill = parse_map(args.sector_fill)
    sector_hollow = set(s.strip() for s in args.sector_hollow.split(",")) if args.sector_hollow else set()
    # A sector with no declared type is its own type, so an --overlap-color
    # written in raw sector names works without --sector-type at all.
    sector_type = {name: name for name in sector_names}
    declared_types = parse_map(args.sector_type)
    sector_type.update(declared_types)
    overlap_color = parse_map(args.overlap_color)

    # A key naming a sector that is not on this figure is either a reused
    # option string (normal, and fine) or a typo (silently uncoloured
    # ribbons, with nothing to distinguish the two). R hard-fails on an
    # unknown type; warn here, because reuse across tissues is deliberate.
    for spec, unknown in (
        ("--sector-fill", [n for n in parse_map(args.sector_fill) if n not in sector_names]),
        ("--sector-type", [n for n in declared_types if n not in sector_names]),
        ("--sector-hollow", [n for n in
                             (x.strip() for x in (args.sector_hollow or "").split(","))
                             if n and n not in sector_names]),
    ):
        if unknown:
            print(f"note: {spec} names {len(unknown)} sector(s) not in this input "
                  f"({', '.join(sorted(unknown)[:6])}); present sectors are "
                  f"{', '.join(sector_names)}")

    for sector in circos.sectors:
        track = sector.add_track((88, 100))
        fill_color = sector_fill.get(sector.name, "#D9E2EC")
        if sector.name in sector_hollow:
            # A bare outline (fc="none") reads as too thin/empty next to a
            # solid-filled sector, but widening lw would grow the ring
            # outward past the track's own (88, 100) band. A low-alpha fill
            # of the same color gives it real visual weight -- lighter than
            # the filled sectors, never confused for one, but not empty --
            # without touching the band's geometry at all.
            track.axis(fc=to_rgba(fill_color, alpha=0.25), ec="none")
        else:
            track.axis(fc=fill_color, ec="none")
        track.text(
            sector.name,
            r=104,
            size=10,
            color="#102A43",
            orientation="horizontal",
        )

    # One chord per (clone, sector-pair) at the clone's real, possibly
    # unequal-width position range on each side -- not one aggregated,
    # equal-width ribbon per sector-pair. A clone with 5 sequences in Ad_GC
    # and 2 in To_GC draws a 5-wide-to-2-wide trapezoid, exactly as it would
    # in circos_clonal_overlap_v2.R. Normal links are drawn first, then
    # highlighted ones on top in full-strength color -- the same "draw the
    # important thing last" ordering as before, just per clone now instead
    # of per pre-aggregated pair.
    normal_links = []
    highlight_links = []
    zero_width = 0
    # sorted(), not the set itself: Python randomises string hashing per
    # process, so iterating shared_clones directly draws the ribbons in a
    # different order every run. The ribbons are alpha-blended and overlap, so
    # that order is visible -- the same input produced figures differing in
    # ~4% of their pixels between two runs, which makes a figure impossible to
    # regenerate and any visual diff meaningless.
    for clone_id in sorted(shared_clones, key=str):
        sectors = sorted(clone_sectors[clone_id])
        is_hl = clone_id in highlighted_clones
        # In "clone" scope every link of this clone carries the same
        # definition -- every type the clone reaches. In "pair" scope (what
        # the R version does; it notes it cannot colour 3-way overlap) the
        # definition is just the two types the link itself connects.
        clone_types = [sector_type[s] for s in sectors]
        for left, right in itertools.combinations(sectors, 2):
            lpos = positions.get((left, clone_id))
            rpos = positions.get((right, clone_id))
            if lpos is None or rpos is None:
                continue
            l0, l1 = lpos
            r0, r1 = rpos
            # Weighed by SEQUENCE COUNT, not by span width. Under
            # --span-mode r a span is n-1 wide, so an n=1 side has width 0 and
            # the default --min-link-weight 1 threw the ribbon away before it
            # could be drawn: 28-43% of ribbons across this project's real
            # inputs, mAb ones
            # included, gone with no warning -- and "1 sequence each side" is
            # the commonest kind of shared clone there is. The R reference
            # applies no threshold at all. Keeping the threshold in sequences
            # also makes it mean what --min-link-weight's help says, the same
            # in either span mode.
            weight = span_counts[(left, clone_id)] + span_counts[(right, clone_id)]
            if weight < args.min_link_weight:
                continue
            if l1 == l0 and r1 == r0:
                zero_width += 1
            if args.overlap_scope == "clone":
                color, key = lookup_overlap(overlap_color, clone_types, dedup=True)
            else:
                color, key = lookup_overlap(
                    overlap_color, (sector_type[left], sector_type[right]))
            (highlight_links if is_hl else normal_links).append(
                (left, l0, l1, right, r0, r1, color, key))

    # Highlighted links carry a real overlap key too -- they are just drawn
    # in --highlight-color instead. Counting only normal_links reported a
    # perfectly good definition as a typo whenever every clone matching it
    # happened to contain an mAb, which in this pipeline is common.
    matched_keys = {k for *_, k in normal_links} | {k for *_, k in highlight_links}
    unmatched = sorted(set(overlap_color) - matched_keys)
    if unmatched:
        print(f"note: --overlap-color definition(s) {', '.join(unmatched[:6])} matched "
              f"no ribbon. Definitions are sector types joined by '@' -- same-type "
              f"pairs are written both ways (e.g. 'GC@GC' and 'GC'). Types present: "
              f"{', '.join(sorted(set(sector_type.values())))}")

    if zero_width:
        # --span-mode r reproduces the R version faithfully, and that includes
        # rendering a clone shared by a single sequence on both sides as a
        # zero-width ribbon -- real sharing that is simply invisible. Say how
        # much of it there is rather than let it vanish silently.
        print(f"note: {zero_width} link(s) have zero width on both sides and will not "
              f"be visible (--span-mode {args.span_mode}); use --span-mode unit to draw them")

    # pycirclize's link() always sets its own `alpha` on the patch (default
    # 0.5), and matplotlib's Patch alpha OVERRIDES any alpha channel baked
    # into the color string wholesale rather than combining with it -- so an
    # 8-digit RGBA hex here (the previous #48658180 / #243B53B3) had its own
    # alpha silently discarded every time. --link-alpha must be passed as
    # the actual `alpha=` kwarg to have any effect; the colors themselves are
    # plain opaque hex.
    for left, l0, l1, right, r0, r1, color, _key in normal_links:
        circos.link((left, l0, l1), (right, r0, r1),
                    color=color or "#486581", ec=color or "#243B53",
                    lw=0.3, alpha=args.link_alpha)
    for left, l0, l1, right, r0, r1, _color, _key in highlight_links:
        # Full-strength color regardless of size: this is what a viewer
        # needs to be able to spot at a glance, not another weight-encoding
        # channel -- chord width already carries that. alpha=1.0 must be
        # explicit -- pycirclize's link() defaults to 0.5 otherwise, which
        # silently contradicted "full-strength" here.
        #
        # --overlap-color is ignored for these on purpose: which compartments
        # a clone spans is already readable from where the ribbon lands, but
        # "this clone contains one of the panel antibodies" is not readable
        # from anything else on the figure.
        circos.link((left, l0, l1), (right, r0, r1),
                    color=args.highlight_color, ec=args.highlight_color, lw=0.5,
                    alpha=1.0, zorder=5)

    fig = circos.plotfig()
    if args.highlight_col or sector_fill or overlap_color:
        import matplotlib.patches as mpatches

        # Every swatch below is gated on something actually being drawn. A
        # legend entry for a ribbon that is not on the figure is worse than no
        # legend: it asserts a category the reader then looks for and cannot
        # find. --overlap-color and --sector-fill are both meant to be written
        # once and reused across tissues and subjects, so unused entries are
        # the normal case, not an edge case.
        drawn_defs = {k for *_, k in normal_links if k in overlap_color}
        plain_normal = any(c is None for *_, c, _k in normal_links)
        handles = []
        for key, color in overlap_color.items():
            # Keyed by DEFINITION, not by colour: two definitions may share a
            # hex, and then a colour-keyed test lists both when only one was
            # drawn.
            if key in drawn_defs:
                handles.append(mpatches.Patch(color=color, label=key.replace("@", " + ")))
        if args.highlight_col:
            if plain_normal:
                handles.append(mpatches.Patch(
                    color="#486581",
                    label="shared clone" if not overlap_color else "shared clone (other)"))
            if highlight_links:
                handles.append(mpatches.Patch(
                    color=args.highlight_color,
                    label=f"shared clone ({args.highlight_col})"))
        elif plain_normal and overlap_color:
            handles.append(mpatches.Patch(color="#486581", label="shared clone (other)"))
        if sector_fill:
            # One swatch per distinct fill color -- --sector-fill maps e.g.
            # both Ad_GC and To_GC to the same hex, so this groups them into
            # one "Ad_GC / To_GC" entry instead of a redundant duplicate.
            # Fixed hex->color assignment (same --sector-fill value every
            # time this is invoked) is what makes this legend identical
            # across separate runs/subjects, not anything computed here.
            # Only sectors that are ON this figure. --sector-fill is written
            # once for every sample and reused per tissue, so it routinely
            # names sectors absent from a given plot -- and the old ordering
            # key called next() with no default on exactly those, raising
            # StopIteration after plotfig() but before savefig(), so the run
            # died having written no image at all.
            by_color: dict[str, list[str]] = {}
            for name, color in sector_fill.items():
                if name in sector_names:
                    by_color.setdefault(color, []).append(name)
            for color in sorted(by_color, key=lambda c: min(
                    sector_names.index(n) for n in by_color[c])):
                # Hollow sectors are drawn at 25% alpha, so a full-strength
                # swatch claimed they look like the solid ones. Split them
                # into their own entry rather than assert an equivalence the
                # figure contradicts.
                for names, alpha in (
                    ([n for n in by_color[color] if n not in sector_hollow], 1.0),
                    ([n for n in by_color[color] if n in sector_hollow], 0.25),
                ):
                    if names:
                        handles.append(mpatches.Patch(
                            color=to_rgba(color, alpha=alpha),
                            label=" / ".join(sorted(names))))
        # y=-0.09, not -0.02: a sector label rotated near the bottom of the
        # circle (e.g. a small To_GC arc) extends down far enough to overlap
        # a legend placed right at the axes edge -- confirmed on real data
        # (SNU10, where To_GC is a thin sector at the bottom).
        # Guarded: every swatch above is conditional on something actually
        # being drawn, so handles can legitimately end up empty (no shared
        # clones, or a --sector-fill naming only absent sectors). ncol=0 then
        # raises ValueError here -- after plotfig() and before savefig(), so
        # the run dies having written no image at all, which is exactly the
        # failure the absent-sector fix was meant to remove.
        if handles:
            fig.legend(
                handles=handles,
                loc="lower center", ncol=min(len(handles), 4), frameon=False, fontsize=9,
                bbox_to_anchor=(0.5, -0.09),
            )
    fig.suptitle(args.title, y=1.02, fontsize=13)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=args.dpi, bbox_inches="tight")

    # A vector sibling is written next to every raster output by default --
    # figure-ready without a second invocation -- unless --output is already
    # the same format as --output (nothing to duplicate), or opted out.
    fmt = "none" if args.no_eps else args.vector_format
    if fmt != "none" and output_path.suffix.lower() != f".{fmt}":
        if fmt == "eps" and args.link_alpha < 1.0:
            print(f"warning: EPS cannot carry transparency, so the "
                  f"--link-alpha {args.link_alpha} ribbons will be flattened to "
                  f"opaque and overlap into a solid mass. Use --vector-format pdf "
                  f"(or svg) for a vector copy that matches the raster one.")
        vec_path = output_path.with_suffix(f".{fmt}")
        fig.savefig(vec_path, dpi=args.dpi, bbox_inches="tight")
        print(f"also wrote {vec_path}")


if __name__ == "__main__":
    main()
