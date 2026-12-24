# Plan: the eighth slice

The loop is the seventh slice's ([../seventh-slice/loop.md](../seventh-slice/loop.md)), one lane; the items are
[checklist.md](checklist.md).

Work id `eighth-slice`. Five small needs a host drawing a genome and its proteins met, each restated in Seq\*'s own
terms below (S21–S25), in a batch of small fixes to the shared packages beside core's `slice-7`. Each is a small,
additive change with a test shown failing without it; a part too large for a small fix is moved out with its reason.

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| first to seventh slice, close-out | version 1, a host's own objects | closed, each with its record |
| eighth-slice | small fixes a host met | pLDDT's bands, the genetic codes, a band's minimum width, a section's fold, its line's track |

## The needs

| # | Need | Evidence | Stands |
|---|---|---|---|
| S21 | **pLDDT's bands closed above**, as AlphaFold DB's and Mol\*'s own (`> 90` very high, `> 70` confident, `> 50` low) | `theme/schemes.ts` `plddt`: a `binned` palette, edges `[0, 50, 70, 90, 100]`, its bins closed below: 90 reads very high, 70 confident, 50 low (`theme/_test/theme.test.ts`: `num(50)` the second bin, `num(90)` the last) | wrong at the three inner edges |
| S22 | **The NCBI genetic codes beyond 1, 2 and 11** in a codon map's `table`: a genome whose record names `transl_table=4` (UGA tryptophan) | `resolve/codon.ts` `GeneticCodes`: 1, 2, 11; another `table` is `seq.resolve.map.table` and the map has no code | missing |
| S23 | **A minimum width for the selection's and a highlight's band**: a gene of 453 bp on a 580,076 bp genome, selected, is 0.28° of a ring's rim, a one-pixel spoke at 1,400 × 900 | `render/tracks-emphasis.ts` `paintRanges`: a range's band its own extent, at least one device pixel | missing |
| S24 | **`setSectionFolded` draws the fold**: today a folded section is drawn as its line only once the groups chunk is loaded (`render/tracks.ts` `linedSection`), which a host calling `view.setSectionFolded` on a spec with no group and no `folded` has not loaded; and a section of blocks folds to its line too | `viewer/src/models/view.ts` `setSectionFolded` publishes only; `linedSection` needs `GroupsHooks.lineBands` and `!section.blocks` | the load: missing; blocks: moved out (below) |
| S25 | **A section names the track its folded line draws**, as a group names its summary: a section whose first track with a summary form is a looks band over its residues folds to that band, its confidence lost | `render/section-line.ts` `lineBands`: the first shown track with a summary form | missing |

## Approach

- **S21**: a `binned` palette's `closed` param, `below` (when absent: today's, Mol\*'s value palettes') or `above` (a
  value on an inner edge in the bin below it; the first edge closed too). The `plddt` scheme writes `closed: above`.
  `toMvsPalette` writes the edges as they are (MolViewSpec's discrete palette is closed below: the edges' own values
  read one bin up there, said in the spec). Why a param and not the scheme's own function: a palette of bands is the
  data's, and the legend's steps read the same.
- **S22**: every standard NCBI table in `GeneticCodes` (1–6, 9–16, 21–33), their amino acids and starts as NCBI's
  `gc.prt` writes them. Ids NCBI never assigned (7, 8, 17–20) stay `seq.resolve.map.table`.
- **S23**: the render config's `emphasis.minBandPx` (0 when absent: today's look): the selection's tint and outline
  and a highlight's tint, band and outline widened about their middle to at least this many CSS px where a range's
  piece is narrower, kept inside the axis's span; a run a highlight's stripes cut (no real end) is not widened. The
  range is unchanged: hits, words and the selection's ranges read the data's extent. On a ring the minimum is in its
  strip's frame, warped as the band is.
- **S24**: `ViewModel.setSectionFolded(s, true)` loads render's groups chunk when it is not (`loadGroups`) and
  publishes again when it lands; `groupsLoaded()` says whether it is. **Moved out: a section of blocks.** The blocks'
  layers are placed per block by track index, and a line's band is no track of the section (`trackOf: -1`); a stack
  lays a row a block, against F2 (the line's height fixed). Its line is a design question (one row of chips? the blocks'
  summary?): to the TODO with its trigger, not a small fix.
- **S25**: a section's `summary` (language `0.13.0`): the id of one of its tracks (a group's track by
  `<group>/<track>`), the band its folded line draws; absent, `auto` (the first shown track with a summary form, as
  today). The named track drawn with no summary form, or hidden, leaves the row empty. `seq.lang.section.summary`
  (error) where it names no track of the section. Why a section's own param: a group's summary is its own track drawn
  only while folded; a section's line names one of its tracks shown open too.

## Public API

All additive, Seq\* unreleased (no break recorded): `binned.closed`, `section.summary` (the language to `0.13.0`, the
version tests moved), `RenderConfig.emphasis.minBandPx`, `GeneticCodes` grown, `groupsLoaded`.

## Tests (lane)

- S21: `theme/_test/theme.test.ts` (quick): the scheme's bins at 50, 70, 90 and just above; a binned palette's
  `closed: above` at its edges and its domain's ends; MolViewSpec's conversion.
- S22: `resolve/_test/encodings.test.ts` (quick): table 4's UGA as W, a start of 4's; the tables against a few known
  codons; `geometry.test.ts`: table 4 resolved, an unassigned id still reported.
- S23: `render/_test/emphasis-min-band.test.ts` (quick): a one-position selection's tint and outline at least
  `minBandPx` wide on a track, a highlight's too, none widened at 0 (today's), its hit unchanged.
- S24: `viewer/src/_test/section-fold.test.ts` (quick, jsdom): a fold set on a viewer whose groups chunk is not
  loaded draws its line after the load.
- S25: `lang/_test/lang.test.ts` (quick): valid, the issue; `render/_test/section-line.test.ts` (quick): the named
  track's band, a group's track, an empty row for a track with no form.

## Checks

The repository's (`tsc -b`, lint, format, the quick lane over `packages/seq`) and the instance's
(`../../AGENTS.md`, Checks).

## Out of scope

The blocks half of S24 (above). The legend's row for a folded section's line.
