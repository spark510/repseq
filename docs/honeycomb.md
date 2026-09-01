# Honeycomb mosaic plot

One clone is a hexagonal patch; one small hexagon inside it is one sequence,
coloured by category. Clones are packed largest-first along an Archimedean
spiral, so expanded clones sit in the middle and the rare ones fan out.

Unlike a bar chart of clone sizes, this keeps *composition* visible. A clone
that is half memory B cell and half plasma cell reads at a glance, and a mAb
spike-in that falls inside a repertoire clone is a coloured cell inside that
clone's patch rather than a separate row.

## Quick start

```bash
python -m repseq.cli.honeycomb \
  -i mu_freq_heavy_SNU08.tsv -o honeycomb.pdf \
  --color-by tis_ctype \
  --palette "Ad_PC=#ffd45d,To_PC=#ffad7d,Ad_GC=#a0e1ff,To_GC=#c6e1ff,Ad_MBC=#b7ffb5,To_MBC=#e9caff" \
  --min-clone-size 10
```

To see the figures without any data of your own:

```bash
python examples/honeycomb_example.py -o honeycomb_demo
```

That writes two figures from a synthetic repertoire. Example images are not
committed: anything rendered from study data carries sample names and clone
IDs, which this repository keeps out of git (see the patient-identifying
entries in `.gitignore`).

## Choosing what to colour by

`--color-by` takes the columns whose *values* become categories. Each column is
a facet, and **each facet counts every sequence once** — so listing two facets
double-counts, and clones end up with more coloured cells than they have
sequences. The CLI warns, and the renderer truncates.

List what a given `--color-by` would produce, then pick:

```bash
python -m repseq.cli.honeycomb -i db.tsv -o /dev/null \
  --color-by seq_type,tissue,cell_type --list-categories

python -m repseq.cli.honeycomb -i db.tsv -o hc.pdf \
  --color-by seq_type,tissue,cell_type \
  --categories Ad_PC,Ad_GC,Ad_MBC,To_PC,To_GC,To_MBC
```

Colours are laid down in `--palette` / `color_map` order, so a category
occupies the same part of every clone and patches stay comparable. Sequences
matching no category are padded grey.

## Multi-label fields

Binding specificity is often recorded as one field holding several labels
(`influenza@RSV`). `--keyword-col` counts each keyword separately, so one
sequence can contribute to more than one category:

```bash
python -m repseq.cli.honeycomb -i db.tsv -o hc.pdf --color-by tissue \
  --keyword-col binding --keywords influenza,RSV,SARS_CoV_2
```

Note this is exactly the case that can push a clone's category counts past its
size; that is expected here, and the truncation warning names it.

## mAb spike-ins

To show only the clones a monoclonal antibody landed in, and label them:

```bash
python -m repseq.cli.honeycomb -i mu_freq_heavy_SNU08.tsv -o mab_clones.pdf \
  --color-by tis_ctype --only-clones-with seq_type=mAb --label clone_id
```

## Sizing and layout

| Option | Effect |
| --- | --- |
| `--min-clone-size` | Drop small clones. Usually needed: a repertoire is mostly singletons, and on a full view they crowd the expanded clones into a small core. |
| `--size-thresholds` | Size buckets placed before one another, so big clones claim the centre. |
| `--gap` | Spacing between clones. |
| `--center-count` / `--center-gap` | Tighter spacing for the first N clones, for a denser core. |
| `--cell-scale` | Size of one sequence's hexagon. |
| `--stats-out` | Write the per-clone layout and category counts as CSV. |

## Performance

Rendering is one `PolyCollection` for the whole figure, so it does not care how
many sequences there are. Packing does: it walks the spiral testing collisions,
so it scales with clone count rather than sequence count.

Measured on a real repertoire (48,456 sequences):

| Clones | Packing | Rendering |
| --- | --- | --- |
| 352 (size ≥ 10) | 2.2 s | ~1 s |
| 22,858 (all) | 184 s | ~1 s |

The full view is rarely the one you want anyway — see `--min-clone-size`.

## Python API

```python
from repseq.clone_info import summarize_clone
from repseq.honeycomb import counts_to_dict, pack_clones, plot_honeycomb

summary = summarize_clone(db, col_clone="clone_id", col_vec=["tis_ctype"],
                          order_by_size="decreasing")
summary = counts_to_dict(summary, list(color_map))
layout = pack_clones(summary, size_thresholds=(50, 10))
fig, ax = plot_honeycomb(layout, color_map, save_path="honeycomb.pdf")
```

`pack_clones` returns one row per clone (`gx`, `gy`, `r`, `clone_size`,
`color_counts`), so a layout can be inspected, filtered or re-plotted without
recomputing it.
