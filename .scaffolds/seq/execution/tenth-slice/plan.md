# Plan: the tenth slice

The loop is the seventh slice's ([../seventh-slice/loop.md](../seventh-slice/loop.md)); the items are [checklist.md](checklist.md).

Work id `tenth-slice`. A zoomed view gets a way back, and a zoomed-out one a way to be read: a view moved by a host's
focus returns when the focus ends, one control shows the whole sequence, and a **lens** shows what is under the pointer
large. The author (2026-12-24): "clicking (focusing) a residue zooms the sequence view, but clearing the focus doesn't
zoom the seq view back"; "how can we allow for easy sequence view reset?"; "add a dynamic tool-tip/popup to the sequence
view so in the "zoomed out view" you can easily see the section you are looking at in detail … this would be general
seq* functinality, and it should be configurable, you should be able to determine what the "zoom" shows, be extensible
as anything else"; "this should work for genome rings etc too"; that it is a new idea others would use if it works; and "maybe it should be a "smaller instance" of the viewer too? so it could be
"pinned" and interactive too? … where we render the lens (wheter a popover or a separate part of the document) should be
decide by the aapp composition".

Part of the polish of 2026-12-24 ([the index](../../../workspace/plans/struct-polish.md)). Evidence:
`struct/execution/slice-10/audit/lens.md`, `struct/execution/slice-10/audit/interact.md`.

## Done when

- In Struct\*'s band: focus, then clear, gives the range from before the first focus; moved by hand between, it stays.
- A person who has never seen the band finds the way back to the whole sequence without being told.
- On a chain of 400 residues in a 1,200 px band the residue under the pointer and its neighbours are read without a zoom.
- An example with no `@molstar/struct-*` import turns the lens on, changes what it shows, and gives its own picture.
- The same lens stands in a popover or in an element of the page by one line of the composition; pinned, it is panned, hovered and
  selected in like any view, and the two views show one selection.
- With a lens pinned the pointer still gives another, and both can be pinned side by side.
- The view under the lens neither lays out again nor reads as unsettled while the pointer moves.

## The designs

| Design | Lanes |
|---|---|
| the way back ([drafts/lens.md](drafts/lens.md), 9; into `design/structure-syncing.md`) | BACK |
| the lens ([drafts/lens.md](drafts/lens.md)) | LENS-MOCK, SEAM, LENS-VIEW, LENS-PLACES, VALUES, LENS-BAND, LENS-2D, LENS-RING |

## Stages and lanes

### Stage 1: the way back

Alone, no lens needed, and first: with a quick way back, how much a lens is needed is judged fairly.

- **BACK** (normal): `HostSide.onFocus(target | null)`; `focus.cleared: 'back' | 'fit' | 'keep'`; the hand's moves counted;
  `ViewModel.fitted`; the navigator's `fitControl`; Struct\*'s adapter passes the `null`.
- Small: `density.letterMinPx` and `dotMinPx`, read by nothing, removed (breaking, unreleased); a lazy header menu whose
  chunk failed can be opened again.
- **LENS-MOCK** (normal): one page, chains of 137, 400, 2,000 and 35,000 residues in a 90 px band; `steadyPx` 0, 4, 8; above
  and below; in a popover and in a strip under the band; held; the host's label at the corner and at the cursor; one overview that is
  not Seq\*'s. It measures what a second viewer costs: made, and in a frame while it follows.
- Gate 1: the way back used, once by someone who has not seen it; the mock played; the lens agreed, changed or dropped.

### Stage 2: the lens (only if Gate 1 says so)

- **SEAM** (core): `SeqViewerSpec.over`; the overlay's slots a view; a wanter's own `settled`, `ambient`; the cursor a viewer's own. Its test: two
  viewers interleaved, either retired first.
- **LENS-VIEW** (normal): `createLenses`, the follower first, then pins; the picture contract, the `tracks` picture; the allocation cases.
- **LENS-PLACES** (normal): the popover, one floating surface with the hover card; an element of the page; keys; an entry of its own; the
  example with no Struct\*, both places.
- **VALUES** (small): the column of what is here, off by default; the readings, the application's cells; the hover card's rows from the same cells.
- **LENS-BAND** (normal): Struct\* composes all of it: the lens, pins, the way back, the values; its settings in the Sequence menus. The extensions' tracks
  are struct `slice-10`'s SEQ-TRACKS.
- Gate 2: used in the app on 1TQN and a ribosome, and in the example.

### Stage 3: every layout

- **LENS-2D** (normal): `rows` and `cells`. **LENS-RING** (small): a plasmid, a genome ring, Rondo's own picture.
- The novice pass (once), the measurements, the last gate, Finalize.

## Research

None. Whether one can use it on a touch screen is tried in the mock, not researched.

## Measurements

| What | Command | Budget | Stage |
|---|---|---|---|
| a lens made; a frame while it follows, both viewers | LENS-MOCK's page, by hand; then `test:perf` | set at Gate 1 from the mock; a frame within 8 ms as a start | 1, 2 |
| a move within a cell | `pnpm -C packages/seq/core test:perf` | 0 B | 2 |
| a new window's layout | the same | p99 under 2 ms at a million positions, from 0.15 ms at 35,000 (layout alone, built libraries of 2026-12-19) | 2 |
| the view under it | the same | not laid out, not unsettled | 2 |
| the viewer without the lens | `node packages/seq/_measure/sizes.mjs` | +2 kB gzipped, from Stage 1's end | 2 |

## Gate 0

1. **Clearing a focus: back to the range before, or to the whole?** Recommended: back, and nothing if moved by hand since.
2. **The band has "no controls of its own"** (`packages/struct/viewer/_spec/scene.md`). Recommended: one, only while zoomed.
3. **The lens on by default?** Answered (the author, 2026-12-24): nothing at Seq\*'s level, no default place either; Struct\* composes it.
4. **A lens over an overview that is not Seq\*'s?** Recommended: an example, no API: a small viewer and `view.setRange` do it (changed by the review).
5. **The lens is a small viewer over the same data, its place given by the application** (the author's idea of 2026-12-24, drafted in
   [drafts/lens.md](drafts/lens.md), 0). Recommended: yes, unless the mock's figures say a viewer cannot follow the pointer.

At Gate 1, on the mock: the host's label as the lens's caption when it is set to the cursor (recommended: yes); in Struct\*, a popover or a strip
under the band.

## Risks, and out of scope

- One surface with two timings (the lens follows, the card's rows join at rest) may jump: the riskiest part of the look.
- `rows` and `cells` need a second axis the renderer serves but nobody has tried.
- A viewer over another is new, and touches the constructor and the store: SEAM is its own lane, merged alone.
- The mock's second viewer shares nothing: its cost is an upper bound.
- Out: a fisheye, a lens in an export.
