# Plan: the ninth slice

The loop is the seventh slice's ([../seventh-slice/loop.md](../seventh-slice/loop.md)), one lane; the items are
[checklist.md](checklist.md).

Work id `ninth-slice`. The rest of the needs a host drawing a genome, its data and its proteins met (after the eighth
slice's), each restated in Seq\*'s own terms below (S26–S33), in a batch of changes to the shared packages on its own
branch. Each is a small, additive change with a test shown failing without it; a need found already met is reported,
not redone; a part too large or not yet designed is moved out with its reason.

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| first to eighth slice, close-out | version 1, a host's own objects, small fixes | closed, each with its record |
| ninth-slice | colouring a genome by data; a genome's records; the legend's buttons | values over a genome's sequences, a dense layer's colours, GenBank's translation and DBLINK, the eye outside the listbox; a section of blocks' fold designed |

## The needs

| # | Need | Evidence | Stands |
|---|---|---|---|
| S26 | **Values over a genome's sequences**: inline `values` over an assembly (a value a position of each sequence), and a `values` (or `ranges`) node whose `target` is one derived sequence, by its form `(sequence :name chr)` under the assembly or by the assembly's `sequence` override of it | `resolve/genome-data.ts`: inline values over an assembly say `seq.resolve.assembly.inline` and read nothing; `resolve/model.ts` `ref` looks a target up among the data's own nodes, so a derived sequence's address (a system, no node) or an override (a child of the assembly) is `seq.resolve.ref.missing` | missing |
| S27 | **Ranges coloured by a number** through a continuous palette | a `rows` column the language does not name (`score`) rides along in the table (`inlineRanges`' custom columns; a plain number list held as text and read back as a number by the field form), and a `field` form over it with a `continuous` palette colours each item and keys a ramp, on a sequence and over an assembly (probed on the base) | **already met**: the `rows` description names only `label`, `category`, `strand`, which read as "only these"; its doc says the rest ride along, and a test pins it |
| S28 | **A dense ranges layer keeps its colours**: more rows than its box's pixels at the density step is one heat strip in the density tokens, so a coloured layer (a readout a gene a row over a whole genome's ring) shows no colour | `render/ranges.ts`, `dense = step === 'density' && n > box.width`; `ranges-density.ts` counts a device column and paints low to high | missing |
| S29 | **GenBank's `/translation` kept**: a CDS's protein letters | `runtimes/genbank-parse.ts` `startQualifier`: `skip` for `translation` (`.translation`, info) | missing |
| S30 | **GenBank's DBLINK kept**: a record's links (`Assembly: GCF_000027325.1`, `BioProject: …`) | `genbank-parse.ts` `Read`: DBLINK is a header field skipped (`.header`) | missing |
| S31 | **A band down a grid's second axis in a colour a host gives** | a highlight channel (`highlight.set` with its `color`, `style: 'band'`) on a grid's system draws its rows down y (`render/grid-emphasis.ts` `drawRowHighlights`; a `band` a bar at the plot's leading edge) and its column band across x; tested (`render/_test/highlights-edges.test.ts`, "the grid: rows striped …") | **already met** by a host's channel; a spec's ranges row projected down a grid's y is not (see Out of scope) |
| S32 | **The legend's buttons outside its listbox**: a layer's eye and a legend's "+n" are buttons inside the listbox's groups, where a listbox holds options and groups of options (axe 4.14: `aria-required-children`) | `viewer/src/mount-legend.ts`: one listbox, each legend a `group` in it holding its title, its eye and its "+n" | wrong |
| S33 | **A section of blocks folds to its line** (an assembly's chromosomes) | `render/tracks.ts` `linedSection`: `!section.blocks`; the eighth slice moved it out (TODO: "A section of blocks folds to its line") | design below; not built |

## Approach

- **S26, inline values over an assembly**: a `values` node's `name` column (category, one a value; language `0.14.0`),
  as a matrix's items name theirs: required where `target` is an assembly, refused elsewhere, one a value
  (`seq.lang.data.names`, the existing check). A sequence's values are its positions in order, from its start; values
  naming no sequence (a null, no string) or one the assembly lacks are left out and counted, and values past a
  sequence's length are left out and counted (`seq.resolve.assembly.name`, `seq.resolve.assembly.bounds`, as the other
  inline data over an assembly); one inline `seq` source over every sequence named (`genome-inline.ts`), each
  sequence's values a `positions` table. `seq.resolve.assembly.inline` goes (nothing left that it says). Why a name
  a value and not the sequences joined in the assembly's order: an order and an `include` are the figure's, and a
  value's sequence must not move when either does; the matrix decided the same.
- **S26, a target on a derived sequence**: resolve takes a `ranges` or `values` target that names a derived sequence of
  an assembly, by its form (`/data/g/(sequence :name chr17)`, its name through the assembly's names rule: `17` is
  `chr17`) or by a `sequence` child of the assembly (`/data/g/chr17`, its `name`, else its id): the node is on that
  system as on any sequence. While the assembly is pending (its source not open, the genome chunk not landed) the node
  waits, no issue; a name the assembly lacks, or a sequence its `include` leaves out, is `seq.resolve.ref.missing` as
  today. Why: a derived sequence is a system like any other once derived; a host writing one chromosome's signal names
  it, never the whole assembly.
- **S27**: no code. The `rows` description's doc says a table's other columns ride along (a theme reads them by name:
  a number through a palette or a scale); a test pins a `continuous` field form over a `score` column, on a sequence
  and over an assembly, its fills and its ramp.
- **S28**: a dense layer whose colour reads its items (no `constant`) paints the strip in its theme's colours, a device
  column each: a `continuous` palette the colour of the column's mean value (each item covering the column counted
  once a column it covers), any other the colour most items covering the column take (the layer's colour groups, as a
  merged run's majority; ties to the earlier group); a column no item covers is clear. Its legend is the channel's
  (the values painted: the groups that won a column); a layer of one colour, a source's density bins and the overflow
  row keep the count strip. The render config's `ranges.density` (`theme`, the default; `count`: the heat strip as
  today). Why a mean and a majority: the colour must say what the data says at the column, and a count says neither;
  a reduce a host names (max, sum) is past this need.
- **S29**: `GenbankFeature.translation`: a CDS's (any feature's) `/translation` letters, whitespace dropped, within
  `maxQualifierBytes` (past it the feature keeps its other qualifiers and the translation is left out, said), letters
  outside `[A-Za-z*-]` left out and said (`.translation`, warning). Not a qualifier and not a ranges field: a protein's
  letters are no category, and a whole genome's would be a column of hundreds of kB. `GenbankItem.translation` carries
  it to a host reading the runtime's items; `.translation` (info) no longer says "not read".
- **S30**: `GenbankRecord.dblink` and `GenbankRecordInfo.dblink`: DBLINK's lines as `{ name: values }` (`Assembly`,
  `BioProject`, `BioSample`, `Sequence Read Archive`), a line `Name: a, b` its values split at commas, a continuation
  line without a `Name:` more values of the last name; each value within `maxQualifierBytes`, at most `maxQualifiers`
  names. DBLINK no longer counts in `.header`.
- **S32**: each legend its own listbox (its options only, named by its title), the legend's title, eye and "+n" around
  it in the legend's `group` (outside every listbox); the legends' listboxes share one roving focus as the one listbox
  did: one Tab stop (the listbox holding the focused entry, `tabIndex` 0, the others −1), arrows across legends moving
  the focus to the next listbox, `aria-activedescendant` on the focused listbox. The layout keeps its place: a group
  wraps its title, eye, entries and "+n" as one flow (the listbox a flex child taking the rest of the line).
- **S33 (designed, not built)**: below, Open questions.

### S33, a section of blocks folded to its line

What it is: a section `of` an assembly (a block a chromosome), folded, drawn as one `section.line` (24 px) high like a
section of tracks (F1, F2): its header inline over the row's start (chevron, name, positions in view), and its band
the summary track's (the section's `summary`, else its first shown track with a summary form).

How it would be built: the line lays the blocks as one row whatever the section's arrangement (`BlockRow` along the
line, the gaps between blocks as open), each block's strip drawing the summary track's layers on that block's system
(the blocks layout finds a block's layers by track index: the line's band takes the summary track's index instead of
`-1`, so the per-block lookup holds); hits per block as an open row's; the line's key the folded flag and the row.

Open questions for the author:

1. **What the line shows of a stacked section** (a row a chromosome open): all blocks in one row (the genome at a
   glance; a 24 px line of 25 chromosomes, a chromosome a few tens of px), or only the blocks in view, or the first?
   Recommendation: all blocks in one row (a folded genome reads as the whole genome; the ring and the navigator draw it
   so).
2. **Its positions in view**: a section of blocks has a span a block; the line's muted text says the blocks in view
   (`chr1–chr5`) or the total length? Recommendation: the blocks' names in view, first to last.
3. **A block's own `include` and `direction`**: kept on the line (a reversed block reads reversed)? Recommendation:
   kept: the line is the section, smaller.
4. **The summary layers' forms per block**: a ranges layer in `lanes: one` and a values layer as a strip, as F1; a
   pairs layer (links between chromosomes) has no summary form and leaves the row empty. Agreed by F1 already.

Why not built now: (1) decides the layout's shape (one row vs the arrangement kept), and the blocks layout's per-block
lookup by track index is shared with the open rows, so building before the answer risks the open rows' hits and keys.
The TODO's line keeps its trigger (a host folding an assembly's section).

## Language

`0.14.0`: a `values` node's `name` column (S26). Every extension's `requires` moves to `0.14`, Struct\*'s band view's
too, as the eighth slice did for `0.13`; the version tests move.

## Public API

All additive, Seq\* unreleased (no break recorded): `values.name` (the language), `RenderConfig.ranges.density`,
`GenbankFeature.translation`, `GenbankItem.translation`, `GenbankRecord.dblink`, `GenbankRecordInfo.dblink`. The legend
part's DOM (S32) is a part's, not an API: a host reading `[role="listbox"]` as one element finds one a legend.

## Tests (lane)

- S26: `resolve/_test/assembly-values.test.ts` (quick): inline values over an assembly drawn on each block, a value
  naming no sequence and one past a length counted; a values node on a derived sequence by its form, by an alias name,
  by an override; a name the assembly lacks still `ref.missing`; a pending assembly waits silent. `lang/_test`: the
  `name` column required over an assembly, refused elsewhere, one a value.
- S27: `render/_test/ranges-number-color.test.ts` (quick): the fills and the ramp, on a sequence and over an assembly.
- S28: `render/_test/ranges-dense-color.test.ts` (quick): a categorical layer's dense strip a column's majority, a
  continuous one a column's mean, a constant one the count strip, `ranges.density: count` the count strip, its legend.
- S29, S30: `runtimes/_test/genbank.test.ts` (quick): a CDS's translation over lines, one too long, one not letters;
  DBLINK's names and values, a continuation, the record info.
- S32: `viewer/src/_test/legend-part.test.ts` (quick, jsdom): every listbox holds options only (no button, no other
  role), one Tab stop across legends, the arrows across a legend's end; the existing legend tests moved to the new DOM.

## Checks

The repository's (`tsc -b`, lint, format, the quick lane over `packages/seq` and `packages/struct`, the medium lane
where it covers them, `check:workspace`) and the instance's (`../../AGENTS.md`, Checks).

## Out of scope

- S33's build (above).
- A spec's ranges row (a looks band in the section a grid follows) projected down the grid's y: a layer drawn on a
  grid's second axis is a transposed layer, a design of its own; a host's channel does what S31 asks.
- The GenBank parser outside Seq\*'s runtimes (`@molstar/io`), a CDS's translation served as a protein system of its
  own (a host builds one from `translation`).
