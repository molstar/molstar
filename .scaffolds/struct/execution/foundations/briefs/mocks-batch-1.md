# Brief: mocks, batch 1 (six lanes)

Model: Sonnet (fast). Base: the working tree of branch `struct-viewer` (shared checkout; no worktree). One lane per
mock; lanes run at once, each in its own folder.

## What a mock is

An interactive design mock for the design gate (the principles' §interactive-mocks, the manifest's Mocks line): crude
on purpose, fake data, no performance work, played by the author before the drafts are promoted. It shows the drafted
behavior, including the edge cases the drafts name, so the author can feel it. It is deleted when the built view
lands; no package imports it.

## Where and how

- Your folder only: `packages/struct/storybook/src/_stories/mocks/<Name>/` (one or more `*.stories.tsx` and helpers).
  Never edit files outside it: not `support/`, not another lane's folder, not the drafts, not `package.json`.
- Story titles: `Viewer/Design/Mocks/<Name>/<Story>` (the package's Storybook group adds `Struct*/`).
- Read first: `packages/struct/storybook/src/_stories/support/fake-plugin.ts` (the stand-in plugin: `models` as
  read-only reactive states, `commands.run(id, args)` with typed results; scenes `oneStructureScene`,
  `sameNamesScene`, `mesoscaleScene`) and `support/mock-frame.tsx` (`mock()`, `MockFrame` with the commands-run strip
  and design notes). Use them; every user action in your mock runs a command through `plugin.commands.run` (register
  your own stand-in commands with `plugin.register(id, handler)` in your folder when the fake lacks one, named as
  `commands.md` names them).
- Build on `@molstar/ui`'s public components (its `package.json` exports; read each folder's `_spec/README.md`), JSX
  with `/** @jsxImportSource @molstar/ui/dom */`. A good template for a whole shell is
  `packages/ui/src/shell/_stories/demo.tsx` (read it; import only through `@molstar/ui/...` public paths, never by
  relative path into `packages/ui`). Use the design tokens (`var(--msui-...)`), no hard-coded colors except data colors
  (chain colors, swatches).
- The drafts are the spec: `.scaffolds/struct/execution/foundations/drafts/` (named per lane below). Follow their
  names (commands, models, config items) exactly. Where a draft is silent or contradicts another, choose, and write
  it in the mock's design notes as `gap:` or `question:`; where the fake plugin cannot give what the view needs, that
  is a design gap too (`gap: models.X lacks Y`), never reach around it.
- Each story: the default state plus the drafted edge states (empty, crowded, narrow, dark is the toolbar's theme). Put
  `notes={[...]}` on `MockFrame` with what the story checks (`check:`) and what it found (`gap:`, `question:`).
- File header: the Mol\* copyright header with `@author David Sehnal <david.sehnal@gmail.com>` (2026).
- Never name Prism, prism-*, packages/prism, packages/sequences, packages/ai or the "assistant" anywhere.

## Checks (your proof)

From the repository root:

```sh
npx tsc -p packages/struct/storybook/tsconfig.json     # fix only errors in your folder; report others
npx biome check packages/struct/storybook/src/_stories/mocks/<Name>
```

The orchestrator reviews each mock in the browser. Do not stage or commit.

## Report

What stories you made and what each shows; the design notes you wrote (all `gap:` and `question:` lines verbatim);
the check outputs.

## The six lanes

1. **Shell** (`mocks/Shell/`): `views.md` (the shell, its layout, the stage pane, compact and landscape layouts),
   `ux-principles.md` (density, widths), `extensions.md` (places: stage pane, card in the panel's place, canvas
   overlay). The docked shell: rail with Home, Scene, Selection, Snapshots in the head; History, Settings, Help in the
   foot; the command menu in the corner; the stage with its toolbar, the glass empty mark when empty; the stage pane
   beside the canvas (right, and bottom when narrow) holding a placeholder plot; a card opening in the panel's place;
   stories: Desktop, Empty (glass mark), With stage pane, Compact (below `viewerSpec.layout.compactBelowPx`),
   Landscape phone, Embedded.
2. **Scene** (`mocks/Scene/`): `views.md` (Scene: the tree and the inspector; the inspector's form),
   `scene-model.md`, `ux-principles.md` §7 (rows, inspector rules), `commands.md` (parameter UI everywhere),
   `packages.md` (the params form table), `presets.md` (the structure menu's Preset group). The tree (rows: icon,
   label, facts, eye, "…"), lazy Entities with a Loading row, Show all (N) past `viewerSpec.scene.showAllAfter`, same
   names "(2)", long names cut with a tooltip, the inspector below at a fixed height: quick settings (type strip, theme
   tiles, opacity), "Cartoon options (N at default)" fold with a nested group, a type change re-rendering in place
   (opacity kept), an extension theme with its own quick view and editor (PAE cut-off), a param no editor claims ("Edit
   in …"), deep nesting opening as a page with a back row; stories: One structure, Mesoscale, Same names, Type change,
   Extension theme, Deep nesting (narrow).
3. **Selection** (`mocks/Selection/`): `selection.md`, `views.md` (Selection, the selection bar), `ux-principles.md`
   (the gesture matrix, the row-click table, the atom menu), `interaction.md` (a press or a drag, the click slop).
   The selection bar over the stage (summary in Mol\* words, Color, Show as, Hide, Focus, Clear), Restore after a
   clear ("Selection cleared · Restore" toast; `selection.previous`), the selection history, named selections, the atom
   context menu (both modes), a fake canvas with clickable atoms/residues implementing the matrix (click, Shift+click
   extends, Cmd/Ctrl+click toggles, Interact mode selects only with a modifier, a drag past the slop clears nothing);
   stories: Empty, Selected, Cleared and restored, Atom menu, Modes, Named selections.
4. **Commands** (`mocks/Commands/`): `commands.md` (the menu, the sentence, own forms, the Options fold, results,
   keys), `ux-principles.md` §7, `packages.md` (the params form). Use `@molstar/ui`'s real command menu
   (`components/command-menu/*`, `commands/*`; read `packages/ui/src/commands/_spec/README.md`) with a registry of
   Struct\*-named stand-in commands: browsing (empty, a group, a search), a sentence with a target (a query explained,
   not found), "Show as" with its tile grid form, "Color by" with painted theme tiles and an extension theme, a non-flat
   command in the Options fold (a mapped union and an object list), a blocked row with its reason, a failure kept open
   with its message and hint; stories accordingly.
5. **Export** (`mocks/Export/`): `views.md` (Export image), `canvas.md` (the image pipeline, sizes, tiling,
   `export.image.maxPixels`), `features.md` (F-EXPORT-*). The export card in the panel's place, wider: a live preview
   (a fake picture), size presets and custom size, print size (mm/in at DPI), transparency, crop (auto or a dragged
   box with handles and a size readout), axes and scale, a legend option, format, Copy and Download, settling marked
   stale, a huge size warning past the device limit ("tiled"), one export at a time; stories: Default, Print size,
   Crop drag, Huge, Settling.
6. **StagePane** (`mocks/StagePane/`): `extensions.md` (the stage pane place, Model Archive's PAE), `views.md` (the
   stage pane), `interaction.md` (highlight channels). The stage pane beside a fake canvas holding the PAE plot (a fake
   matrix drawn as an image): hover a cell highlights both residues (a `preview` channel) in the fake canvas and the
   sequence strip; drag a box to select ranges (the person's selection never overwritten by a plot without an action);
   tabs when two plots (PAE and a Ramachandran placeholder); resize; empty state "Fetch PAE (AlphaFold DB)"; narrow:
   the pane moves to the bottom, the canvas keeps `viewerSpec.stagePane.minCanvasPx`; stories accordingly.
