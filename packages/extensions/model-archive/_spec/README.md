# Model Archive: the Struct\* entries

`@molstar/model-archive-extension`'s Struct\* entries: a model's quality (pLDDT, QMEAN: ModelCIF's `ma_qa_metric`) as
color themes, the automatic quality preset and a confidence sequence track, and the predicted aligned error (PAE): read
from a ModelCIF's pairwise metric, Model Archive's associated file, or fetched from AlphaFold DB, drawn in a stage pane.
The engine part (`quality-assessment/`, `pae/data.ts`, `pae/associated.ts`) is shared; the v5 entries (`behavior.ts`,
`pairwise/`) stay as they are. This spec is for the Struct\* code (`src/struct-plugin.ts`, `src/struct-viewer.tsx`,
`src/struct/`); code comments cite its sections.

## Two entries, both lazy

- `./struct-plugin` exports `ModelArchive` (a `LazyStructExtension`, plugin › Extensions › Lazy) and the shapes
  (`src/struct/types.ts`: ids, args, the PAE model); `./struct-viewer` exports `ModelArchiveViews` (a
  `LazyStructViewerExtension`). The stubs import `types.ts` only; the loaded parts are `src/struct/plugin.ts` (with
  `afdb.ts`, `matrix.ts`, `track.ts`), `src/struct/viewer.tsx` (the row) and `src/struct/pane.tsx` (with `plot.tsx`).
  Why: the app's start carries the stubs only (about 3 kB with v5's declarations), the rest loads at the first use.
- The plugin stub declares the commands (no params: the start carries none), the `pae` command area, the quality themes
  (name, label, category: listed in Color by; one applied loads the part, so a model with a confidence score loads
  colored by pLDDT), v5's two presets (pure choices: the automatic one colored by the score), the hover's quality line
  (its id; the line the loaded part's), the "Confident pLDDT" keyword (over the loaded part's query symbol) and the
  confidence track (id, label, `auto`: shown by default for a model with a confidence score). The viewer stub declares
  the places: the Scene other row (id, label, `when`), and whole the stage pane (its view a `chunkView`), the toolbar
  button and the atom menu row (viewer › Composition). Their `when`s are coarse and read the model's plain fields, no
  extension code (`mayHavePae`): an AlphaFold DB id (`AF-<UniProt>-F<n>`) in the entry id, label or file header, or a
  ModelCIF listing a pairwise metric or associated files. The loaded row keeps that `when` (a row is never taken away
  once offered): the model's exact `applies` is its `unavailable` (muted, "Not available: This model has no PAE…", Open
  disabled, ⋯ › Hide; ui tree §4).
- Biome holds both entries and `src/struct/` to core, io, model, graphics, query-language, the Struct\* plugin and
  viewer and ui (no `@molstar/engine`): the engine is reached through the hook and the package's own engine modules
  (relative imports). `src/struct/afdb.ts` reads AlphaFold DB's PAE (its JSON and its API's entry).

## Plugin part

- **The engine hook** (plugin › Extensions › Engine hook) registers the pLDDT confidence theme (`plddt-confidence`,
  AlphaFold DB's four fixed bands, its legend) and QMEAN (`qmean-score`), each with v5's `metricId`; the automatic
  quality preset (`model-archive.preset.auto`); the quality property (`ma_quality_assessment`, auto-attach off). No PAE
  color theme: the PAE is the pane's. The plugin's own automatic preset colors a model with confidence by
  `config.presets.auto.qualityThemeName` (`plddt-confidence`) once this theme is registered. Undone with the extension.
- **The model** (`plugin.models.ext['model-archive'].pae`, `paeModelOf`): per structure `applies` (has one, or can fetch
  one: EC-222), `row` (`has`, `service`, `id`, `host`, `fetching`, `error`, `refused`, `size`, `max`, `note`, `matrix`:
  the matrix's identity, so a same-size matrix of another model or metric is a new row; `metrics` and `metric` when the
  model's file has several) and `matrix` (a `PaeMatrix`: residues in author numbering, the values row-major, aligned `i`
  down, scored `j` across, the residues' pLDDT); `structures` (those that apply, in the scene's order), `strips`,
  `shown`. Rows follow each engine update (a load, a replace: EC-40). A model's own matrix is read once per model and
  metric. The status (fetching, error) is the asked model's: another model's is not shown, its count never below 0 (a
  removal and an Undo while a read is in flight).
- **Where a PAE comes from**: the model's own pairwise metric (ModelCIF); else Model Archive's associated file (its
  `ma_entry_associated_files`, a CIF or a zip's entry); else AlphaFold DB for an AlphaFold id: the API's `paeDocUrl` (an
  AlphaFold DB address only), else the conventional file in the model's version, the latest, 6 and 4. A file of another
  version than the model's is kept with a note. A JSON that does not fit the model's polymer residues is refused naming
  both sizes.
- **Commands** (`pae.<verb>`, category "Model quality"):
  - `pae.fetch { structure }`: a read, no step. One read is shared by the asks of one model and one read scope only (a
    narrower scope's refusal never fails another's ask), living while any of them waits: each caller's abort is its own,
    the last one's stops the read (no failure kept). A result for a structure removed or replaced meanwhile is dropped
    (`struct.scene.not-found`), no status kept for it.
  - `pae.show { structure?, target?, metric? }`: a view command. `metric`: one of the model's own (checked). Fetches
    first when needed, records the ask (`shown`: the structure, the target, the target's first residue as the matrix's
    index) and opens the pane (`view.open`, when a viewer is made). No structure: the target's, else the first that
    applies.
  - `pae.set-strips { on }`: the pane's confidence strips, safe, never saved.
  - Failures by code: no structure `struct.scene.not-found`; none to fetch `struct.properties.not-applicable`; the fetch
    `struct.properties.failed` ("Could not fetch the PAE of AF-P69905-F1: AlphaFold DB did not answer.").
- **Reads** (EC-344 lifted): every read goes through the run's asset manager (`ctx.assets`), judged by the run's origin;
  without one it is refused, never read through the engine's. A refusal is never retried at another address.
  `row.refused` is the policy's answer for the person before any press (`plugin.models.readPolicy.check`): the row's
  Open, its primary action and the pane's Fetch are disabled with that reason. `row.host` is the host a fetch contacts
  (an associated file's address is the file's own: the row names it).
- **The quality line and keyword** (`quality.ts`): v5's `showTooltip` line ("pLDDT: 92.3 (Very high)", the average over
  several residues), on by default; the query symbols `model-archive.plddt` and `.qmean` (registered with the
  extension), read from the model's metrics, no property to attach. Read once a model of the file
  (`QualityAssessment.fromModel`, the theme's and v5's query and line too): a file's models have scores of their own,
  and a frame of a trajectory of coordinates those of the model it moves (`Model.getNumInFile`).
- **The confidence track** (`model-archive.confidence`, plugin › Sequence › Tracks): each residue's pLDDT under the
  letters, a chain each, in the four bands (a `binned` palette); its cell is the quality line's words ("92.3", "very
  high"): both from `plddtWords`, a score of a 0–1 metric times 100. On from the start for a model with a confidence
  score (`auto`), offered for no other.

## Viewer part

- **The pane** (`model-archive.pane.pae`, "Predicted aligned error", viewer › Places, Stage pane): docked or floating,
  available while some structure may have a PAE. The picker (from two structures), then the chosen one's state: the
  offer "Fetch PAE (AlphaFold DB)" (the host named), busy "Fetching the PAE from AlphaFold DB…", the failure with Retry,
  or the plot with a Metric picker when the model's file has several. Opened alone (a kept layout), it loads the model
  first.
- **The plot** (`plot.tsx`, ported from `pae/plot.tsx`): the heat map (AlphaFold DB's greens, a pixel a cell) with its
  diagonal, chain boundaries, the axes by chain letter (residue numbers every 20, none within a twelfth of the axis of a
  chain's start, its own or the next one's: "800" was drawn over "B"; a chain left with none, a short chain in a big
  complex, keeps its first multiple of 20 at half that room, where a label centred between two letters fits; a longer
  tick at a chain's start), chain bands for a complex, the pLDDT strips with their legend and toggle, the ticked scale
  (5 Å, 10 Å past 40). Under the scale, so nothing above the plot moves: the pair line ("A 12 · B 40 · 3.2 Å") and the
  box's summary ("Aligned A 47–89", "Scored …", the mean error, Select, ✕).
- **Gestures are commands**: the crosshair `hover.set` (surface `pae`), written only when the cell changes, gone when
  the pointer leaves (the keyboard's cursor stays only while the plot has the focus); a click on a cell `selection.set`
  of the pair (an act, with Restore; never while a box shows: EC-226); a dragged box (new, moved, resized by its edges
  and corners, its handles with resize cursors) marks its aligned range `primary` (its outline, a bar on the left axis)
  and its scored range `secondary` (a bar on the top axis), each range also a segment of the diagonal ((i0, i0)–(i1, i1)
  and (j0, j0)–(j1, j1), the scored one outside the box by design: a range against itself), the aligned wide under the
  scored narrow so both read where they overlap, each cased in a dark and a light outline so it reads on any cell, over
  the heat map and under the box and its handles; in the 3D view's tones (`paeTones`: the look's
  `marking.markPrimaryColor` and `markSecondaryColor`, fuchsia and, in the app, red (the engine's brown), apart from
  pLDDT's bands; following a look change; none fixed in the plot) by `highlight.mark` owned by the pane's id, so the
  viewer clears them when the pane closes (EC-226), and the plot unmarks them when it goes (another structure, its PAE
  gone). The marks carry the owner's names (`highlight.mark`'s `name`: "Aligned range", "Scored range"), which the
  band's legend shows. Select selects both ranges. **The box's hit test**: an edge is grabbed 6 px outside it and at
  most a third of the box's side inside, the nearer of two opposite edges, so a small box keeps a middle that moves it
  (all four edges at once collapsed it to a cell); a press off the box draws a new one, released without a drag it
  clears the box (a box filling the plot leaves no room to draw: its ✕, Escape); Escape during a drag ends it, the box
  as it was. **Its ✕** is `@molstar/ui`'s `OverlayButton` (a control on a drawing) just outside a corner of the box, the
  first of top-right, bottom-right, top-left, bottom-left that fits in the plot, else inside the top-right corner: never
  over a handle (a ✕ clamped into the plot at its edge covered the top-right one). Beside the plot (an image's content
  is presentational), named "Clear the box"; it unmarks, as the summary's ✕ does. In 3D the two ranges are drawn in
  those tones and stay while a hover (the plot's crosshair, a residue) is drawn over them (plugin › Interaction ›
  Channels: marks are their own channel); the sequence band lights them in the same tones (plugin › Sequence › Link).
  Keys in the focused plot: arrows move a cell cursor, Shift+arrows grow a box from it, Enter selects the pair, Escape
  clears the box. `pae.show`'s residue puts the cursor there. Pointer input once a frame (EC-225).
- **The toolbar button** (`model-archive.toolbar.pae`, "Predicted aligned error", the PAE glyph of `struct/glyph.ts`: a
  square split in four with a block on its diagonal; the pane, the row and the atom menu row carry it too): shown while
  a model may have a PAE (before a fetch), pressed while the pane is open and shown (the toolbar part's `pane`, viewer ›
  Stage: `viewer.panes` and `viewOpen`: a docked pane covered by another panel of its group, Settings, stays open on the
  rail with its box and marks, and is not pressed); a press shows it (`pae.show`: it returns with its box) or, shown,
  closes it.
- **The Scene other row** "PAE" (`model-archive.row.pae`): the stub says what it is ("Predicted aligned error, residue
  by residue") and has the Open, which loads the part and opens the plot; its line ("149 residues · 2 chains", "Not
  loaded · AlphaFold DB", "Fetching from AlphaFold DB…", "AlphaFold DB failed"), Open (`pae.show`), the primary action
  "Fetch PAE (AlphaFold DB)" before a fetch, then "Open the PAE plot" (`opens.label`), both disabled with the policy's
  reason (`opens.refused`). Its body explains, never acts (one action: the primary): where the PAE comes from and the
  host, busy, the failure, then what the line does not say (the highest error, the note). Nothing under the row in the
  tree (a tree row is data, viewer › Scene › Other rows): the plot opens from the row's Open, a double-click, and the
  inspector's primary action.
- **The atom menu row** "Show in PAE" (`model-archive.atom-menu.pae`): on an atom of a structure that may have a PAE;
  `pae.show { target }`.

## v5's options

| v5                                                          | Struct\*                                                                                                                                                        |
| ----------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| the pLDDT Confidence theme, its `metricId`, its fixed bands | `plddt-confidence` in Color by, its params and legend; applied on load to a confident model (tested)                                                            |
| the QMEAN theme, its `metricId`                             | `qmean-score` in Color by (tested)                                                                                                                              |
| the presets "Quality Assessment (pLDDT)", "(QMEAN)"         | `ext:model-archive-plddt`, `-qmean` in the preset catalog from the start, in the Preset menu (their slice-3 ids `model-archive.preset.plddt`, `.qmean` aliases) |
| the behavior's `autoAttach` (off)                           | off (tested); `structure.compute-properties` attaches on demand                                                                                                 |
| the behavior's `showTooltip` (on): the hover's pLDDT line   | the quality line, on (tested)                                                                                                                                   |
| the selection query "Confident pLDDT (> 70)"                | the keyword `confident-plddt` in every target field (tested)                                                                                                    |
| the PAE panel's model select                                | the pane's structure picker (tested)                                                                                                                            |
| the PAE panel's data select (a file's several metrics)      | the pane's Metric picker, `pae.show { metric }` (tested)                                                                                                        |
| the PAE plot, its scale and chain ranges                    | the pane's plot, scale, chain bands and axes (tested)                                                                                                           |
