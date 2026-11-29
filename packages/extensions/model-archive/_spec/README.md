# Model Archive: the Struct\* entries

`@molstar/model-archive-extension`'s Struct\* entries: a model's quality (pLDDT, QMEAN: ModelCIF's `ma_qa_metric`) as
color themes, the automatic quality preset and a confidence sequence track, and the predicted aligned error (PAE): read
from a ModelCIF's pairwise metric, Model Archive's associated file, or fetched from AlphaFold DB, drawn in a stage pane.
The engine part (`quality-assessment/`, `pae/data.ts`, `pae/associated.ts`) is shared; the v5 (`behavior.ts`,
`pairwise/`) and Prism (`prism-viewer.ts`, `pae/ui.tsx`, `pae/plot.tsx`, `pae/fetch.ts`, `pae/afdb.ts`) entries stay as
they are. This spec is for the Struct\* code (`src/struct-plugin.ts`, `src/struct-viewer.tsx`, `src/struct/`); code
comments cite its sections.

## Two entries, both lazy

- `./struct-plugin` exports `ModelArchive` (a `LazyStructExtension`, plugin › Extensions › Lazy) and the shapes
  (`src/struct/types.ts`: ids, args, the PAE model); `./struct-viewer` exports `ModelArchiveViews` (a
  `LazyStructViewerExtension`). The stubs import `types.ts` only; the loaded parts are `src/struct/plugin.ts` (with
  `afdb.ts`, `matrix.ts`, `track.ts`), `src/struct/viewer.tsx` (the row) and `src/struct/pane.tsx` (with `plot.tsx`).
  Why: the app's start carries the stubs only (about 2 kB), the rest loads at the first use.
- The stub declares the commands (no params: the start carries none), the confidence track (id, label) and the places:
  the Scene other row (id, label, `when`), and whole the stage pane (its view a `chunkView`), the toolbar button and the
  atom menu row (viewer › Composition). Their `when`s are coarse and read the model's plain fields, no extension code
  (`mayHavePae`): an AlphaFold DB id (`AF-<UniProt>-F<n>`) in the entry id, label or file header, or a ModelCIF listing
  a pairwise metric or associated files. The loaded row's `when` is the model's exact `applies`.
- Biome holds both entries and `src/struct/` to core, io, model, graphics, query-language, the Struct\* plugin and
  viewer and ui (no `@molstar/plugin`, no Prism): the engine is reached through the hook and the package's own engine
  modules (relative imports). `src/struct/afdb.ts` is the Prism reader's logic without its Seq\* import.

## Plugin part

- **The engine hook** (plugin › Extensions › Engine hook) registers the pLDDT confidence theme (`plddt-confidence`,
  AlphaFold DB's four fixed bands, its legend) and QMEAN (`qmean-score`), each with v5's `metricId`; the automatic
  quality preset (`model-archive.preset.auto`); the quality property (`ma_quality_assessment`, auto-attach off). No PAE
  color theme: the PAE is the pane's. The plugin's own automatic preset colors a model with confidence by
  `config.presets.auto.qualityThemeName` (`plddt-confidence`) once this theme is registered. Undone with the extension.
- **The model** (`plugin.models.ext['model-archive'].pae`, `paeModelOf`): per structure `applies` (has one, or can fetch
  one: EC-222), `row` (`has`, `service`, `id`, `fetching`, `error`, `refused`, `size`, `note`) and `matrix` (a
  `PaeMatrix`: residues in author numbering, the values row-major, aligned `i` down, scored `j` across, the residues'
  pLDDT); `structures` (those that apply, in the scene's order), `strips`, `shown`. Rows follow each engine update (a
  load, a replace: EC-40). A model's own matrix is read once per model.
- **Where a PAE comes from**: the model's own pairwise metric (ModelCIF); else Model Archive's associated file (its
  `ma_entry_associated_files`, a CIF or a zip's entry); else AlphaFold DB for an AlphaFold id: the API's `paeDocUrl` (an
  AlphaFold DB address only), else the conventional file in the model's version, the latest, 6 and 4. A file of another
  version than the model's is kept with a note. A JSON that does not fit the model's polymer residues is refused naming
  both sizes.
- **Commands** (`pae.<verb>`, category "Model quality"):
  - `pae.fetch { structure }`: a read, no step. One read however many ask (by the model asked for); a result for a
    structure removed or replaced meanwhile is dropped (`struct.scene.not-found`), no status kept for it.
  - `pae.show { structure?, target? }`: a view command. Fetches first when needed, records the ask (`shown`: the
    structure, the target, the target's first residue as the matrix's index) and opens the pane (`view.open`, when a
    viewer is made). No structure: the target's, else the first that applies.
  - `pae.set-strips { on }`: the pane's confidence strips, safe, never saved.
  - Failures by code: no structure `struct.scene.not-found`; none to fetch `struct.properties.not-applicable`; the fetch
    `struct.properties.failed` ("Could not fetch the PAE of AF-P69905-F1: AlphaFold DB did not answer.").
- **Reads** (EC-344 lifted): every read goes through the run's asset manager (`ctx.assets`), judged by the run's origin;
  without one it is refused, never read through the engine's. A refusal is never retried at another address.
  `row.refused` is the policy's answer for the person before any press (`plugin.models.readPolicy.check`): the row's
  Open, its primary action and the pane's Fetch are disabled with that reason.
- **The confidence track** (`model-archive.confidence`, plugin › Sequence › Tracks): each residue's pLDDT under the
  letters, a Seq\* color layer in the four bands; listed from the stub, a band command showing it loads the extension.

## Viewer part

- **The pane** (`model-archive.pane.pae`, "Predicted aligned error", viewer › Places, Stage pane): docked or floating,
  available while some structure may have a PAE. The picker (from two structures), then the chosen one's state: the
  offer "Fetch PAE (AlphaFold DB)", busy "Fetching the PAE from AlphaFold DB…", the failure with Retry, or the plot.
  Opened alone (a kept layout), it loads the model first.
- **The plot** (`plot.tsx`, ported from `pae/plot.tsx`): the heat map (AlphaFold DB's greens, a pixel a cell) with its
  diagonal, chain boundaries, the axes by chain letter (residue numbers every 20, a longer tick at a chain's start),
  chain bands for a complex, the pLDDT strips with their legend and toggle, the ticked scale (5 Å, 10 Å past 40). Under
  the scale, so nothing above the plot moves: the pair line ("A 12 · B 40 · 3.2 Å") and the box's summary ("Aligned A
  47–89", "Scored …", the mean error, Select, ✕).
- **Gestures are commands**: the crosshair `hover.set` (surface `pae`), written only when the cell changes; a click on a
  cell `selection.set` of the pair (an act, with Restore; never while a box shows: EC-226); a dragged box (new, moved,
  resized by its edges and corners, its handles with resize cursors) marks its aligned range `primary` (yellow: its
  outline, the left axis) and its scored range `secondary` (orange: the diagonal) by `highlight.mark` owned by the
  pane's id, so the viewer clears them when the pane closes (EC-226); ✕ unmarks; Select selects both ranges. Keys in the
  focused plot: arrows move a cell cursor, Shift+arrows grow a box from it, Enter selects the pair, Escape clears the
  box. `pae.show`'s residue puts the cursor there. Pointer input once a frame (EC-225).
- **The toolbar button** (`model-archive.toolbar.pae`, `panel-right`, "Predicted aligned error"): shown while a model
  may have a PAE (before a fetch), pressed while the pane is open (`viewer.panes`); a press opens it (`pae.show`) or
  closes it.
- **The Scene other row** "PAE" (`model-archive.row.pae`): its line ("149 residues · 2 chains", "Not loaded · AlphaFold
  DB", "Fetching from AlphaFold DB…", "AlphaFold DB failed"), Open (`pae.show`), the primary action "Fetch PAE
  (AlphaFold DB)" before a fetch, then "Open the PAE plot" (`opens.label`), both disabled with the policy's reason
  (`opens.refused`); its body says where the PAE comes from, busy, the failure with Retry, or its size and note.
- **The atom menu row** "Show in PAE" (`model-archive.atom-menu.pae`): on an atom of a structure that may have a PAE;
  `pae.show { target }`.

## v5's options

| v5                                                          | Struct\*                                                                                               |
| ----------------------------------------------------------- | ------------------------------------------------------------------------------------------------------ |
| the pLDDT Confidence theme, its `metricId`, its fixed bands | kept: `plddt-confidence` in Color by, its params and legend (tested)                                   |
| the QMEAN theme, its `metricId`                             | kept: `qmean-score` in Color by (tested)                                                               |
| the presets "Quality Assessment (pLDDT)", "(QMEAN)"         | the automatic quality preset and Color by; separate presets not in Struct\*'s catalog (for the author) |
| the behavior's `autoAttach` (off)                           | kept off (tested); `structure.compute-properties` attaches on demand                                   |
| the behavior's `showTooltip` (the hover's pLDDT line)       | for the author: a lazy extension's label lines are not applied yet (EXTHOST)                           |
| the selection query "Confident pLDDT (> 70)"                | for the author: a lazy extension adds no keyword yet                                                   |
| the PAE panel's model select                                | the pane's structure picker (tested)                                                                   |
| the PAE panel's data select (a file's several metrics)      | the first pairwise metric; a choice among several for the author                                       |
| the PAE plot, its scale and chain ranges                    | the pane's plot, scale, chain bands and axes (tested)                                                  |
