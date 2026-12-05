# Brief: mocks, the first extensions (two lanes)

Model: strong (design-heavy). Base: the working tree of `struct-viewer` (shared checkout, the other lane at work). One
lane per extension, both at once; never touch the other lane's folder, `mocks/`, `support/`, `patterns/`, the drafts or
`packages/ui` (importing from them is fine). Do not stage or commit.

## Why

The author: "i suggest we add mocks for two extensions... say modelarchive and alphafolddb's PAE plots and the
command-language one to get the basic pattern, and then we can promote the designs and write the slice plans". These
two mocks are the first of `extensions.md`'s `Struct*/Extensions/<Name>/Mock`: each shows how an extension fills the
viewer's places (extensions.md, The places), and so the pattern every later extension follows. Name the place each part
uses in its `check:` lines.

## Read first, in order

1. [mocks-rules.md](mocks-rules.md) (binding): a mock is a **reference, not the source of truth**; `@molstar/ui`'s
   components only; never invent a field, setting or control the drafts or the extension do not name (write the
   `question:` and draw the least).
2. The patterns, `packages/struct/storybook/src/_stories/patterns/README.md` and its **checklist** (10 steps), and the
   patterns' code: a mock composes these and never sets its own padding, gap, type, hover or selected style. B3: the
   most used custom controls first, the full form below. B6: actions on hover, states always. B9: a command failure is
   a toast in the stage's status line (`StatusModel.post` with Retry/Show); a field's validation stays in place.
3. `../drafts/extensions.md`: The places, Defaults, and your extension's section; `../drafts/visual-language.md`
   (B1–B11); `../drafts/ux-principles.md` §3 (a family's button opens the command menu at its group; every view is
   reachable from what it shows).
4. The mocks this builds on: `mocks/StagePane/` (the PAE plot and the stage pane: in the panel's place or floating,
   Back, Pop out, Dock), `mocks/Shell/` (the real shell with the rail), `mocks/Scene/` (the tree, the "Other" group, the
   inspector), `mocks/Sequence/` (the band and tracks), `mocks/Commands/` (the command menu).
5. The extension's code, for **what it does and which fields it has** (never its look: Prism's UI is not the
   reference): the lane's paths below.
6. The author's words, `.scaffolds/struct/sources/author/README.md`, from "Mocks, batch 1" on.

## Where and how

Folder `packages/struct/storybook/src/_stories/extensions/<Folder>/`, title `Extensions/<Name>/Mock`, one story per
case below, each in `MockFrame` (the banner, the ran strip, the notes with `check:`, `gap:`, `question:` lines) with the
fake plugin and stand-in commands named as `commands.md` and `extensions.md` name them (`<extension>.<verb>`). The panel
docks on the **right** (the stage first, then the panel), as the shell does; or use the real shell as `mocks/Shell/`
does. Fake data in the folder; the extension packages are not imported.

## The two lanes

1. **Model Archive** (folder `model-archive`, name `Model Archive`; extensions.md §Model Archive, F-EXT-MA-1…4;
   `packages/extensions/model-archive/src/`: `pae/` (data, afdb, associated, fetch, operations, plot), `quality-assessment/`
   (pLDDT bands, the auto preset, the themes)). The two sources of a PAE: a ModelArchive model (ModelCIF, the PAE in its
   associated files) and an AlphaFold DB model (fetched). The stage pane "Predicted aligned error" (a structure picker
   when several; the heat map with chain bands, confidence strips and their toggle, the scale; the crosshair lighting
   both residues on the fake canvas and in the sequence; click selects the pair; a dragged box marks both ranges, the
   rest dimmed, with the mean error and Clear), in the panel's place and floating; the scene row "PAE" in the
   structure's "Other" group (its line "149 residues · 2 chains" / "Not loaded · AlphaFold DB", Open, busy while it
   fetches); the empty pane with "Fetch PAE (AlphaFold DB)"; the stage button while a model has or can fetch one; the
   confidence (pLDDT) and QMEAN themes in Color by, with their quick view (the bands as the legend) and cut-off; the
   confidence sequence track; the atom menu row "Show in PAE"; a failed fetch as a toast with Retry. Stories:
   ModelArchive model, AlphaFold DB model (fetch), Box selection, Confidence coloring, Floating, Failed fetch, Narrow.
2. **Command language** (folder `command-language`, name `Command language`; extensions.md §Command language,
   F-EXT-CMDL-1…3; `packages/extensions/command-language/src/`: `language/` (dialects, completion, diagnostics,
   describe), `prism-viewer/` (the console model, its commands), `examples.ts`). The Console rail tab: examples when
   empty; the transcript (per entry: status, dialect, the command, time, output lines with hints, edit and run again);
   the composer with its live line "Enter will …", completions (Up/Down/Tab/Enter/Esc; Mod+I the full list), history,
   Shift+Enter for a new line, the dialect switch, a file dropped on it; a script that fails is all or nothing (one
   step; nothing applied, the line that failed and why); the command menu's prefix rows (`pymol `, `vmd `, `!`); a
   `.pml` file as a load option. Stories: Empty, Transcript, Completions, A failed script, Palette prefixes, Drop a
   script, Narrow.

## Checks (your proof)

```sh
npx tsc -p packages/struct/storybook/tsconfig.json      # no errors in your folder
npx biome check packages/struct/storybook/src/_stories/extensions/<Folder>
```

Then the patterns' checklist, every step, over every story, in light and dark (`&globals=theme:dark`): the alignment
sweep ([`../tools/align-sweep.js`](../tools/align-sweep.js), built with `npx esbuild --minify-whitespace` or pasted
into a Storybook tab's console: `await sweep('struct-extensions-<folder>', { wait: 1200 })`) empty; the column, trailing,
scrollbar, nothing-moves, hover/state, picked and cut-text measurements by script, their numbers in the report.
Storybook is at http://localhost:6007 and reloads on every save (the other lane too): measure from a page that does not
reload (`http://localhost:6007/index.json`), loading each story in an iframe you create there. Open one tab of your own
and close it when done; never 6006.

## Report

The stories and what each shows; per part, the place it uses (extensions.md) and anything the place's contract lacks
("place:" lines); every `gap:` and `question:` line verbatim; every "ui:" line (a look `@molstar/ui` cannot give, with
the measurement); the check outputs; what you did not check.
