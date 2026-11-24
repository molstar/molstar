# Brief: the `@molstar/ui` polish pass

Model: strong. Base: `struct-viewer` (shared checkout). One lane: it owns every `@molstar/ui` change below, so no two
agents edit one component. Do not commit; the orchestrator reviews and commits.

## Why

The author, playing the mocks and the design pages: "there is something "off" about the mocks", then "yes, do the ui
polish pass, even on the "expandable" panel wells etc" (`.scaffolds/struct/sources/author/README.md`, the last
entries). The mocks and the final viewer are built from `@molstar/ui`'s components, so the polish goes into the
components, where every view and extension gets it, never into a view.

## The targets

The author's reference screenshots, in `.scaffolds/struct/execution/foundations/references/` (open them with the Read
tool): `target-section-well.png` (a section as a well: header, a form row, a footer with a reset icon and the primary
action), `target-toolbar.png` and `target-toolbar-menu.png` (the canvas toolbar pill and its picking-level menu),
`target-export.png` (the export card: Image & animation tabs, a preview with a dashed crop box and an Auto-crop chip,
Resolution, Format, Transparent, Axes, a footer with an info icon, the size readout, Copy, Download), and the inspector
described in the visual language's worked example (a caption naming the value above a full-width type strip, painted
theme swatches, sliders with value and unit, a select per choice with a params button). `ours-*.png` and
`inspector-ours-before.png` are what was off. The rules: `.scaffolds/struct/execution/foundations/drafts/visual-language.md`
(all of it; its "Proposed `@molstar/ui` additions") and `packages/ui/src/styles/_spec/README.md` (never contradict it;
extend it where a change adds a rule). The page that shows them: Storybook `Struct*/Viewer/Design/Visual language`
(`packages/struct/storybook/src/_stories/design/`), whose `support.tsx` draws plain stand-ins for what is missing.

## The work, in order

1. **Wells** (`components/expandable`): the section well as in `target-section-well.png`: its surface, radius,
   header height and weight, the body's form on the panel's columns, and an optional **footer inside the well** (a
   leading icon action such as reset, an info line, trailing actions with the primary one in the accent: reuse
   `ActionFooter`'s look). Check `ExpandableList` spacing between wells.
2. **`Segmented`**: full width with equal segments as a strip (an option, e.g. `fill`), icons optically centred, the
   picked segment raised; `lg` exists (32 px segments, 20 px icons): check it against the reference proportions.
   Tabs with icon + word ("Image" | "Animation") as in `target-export.png`.
3. **`Swatches`** (new, `components/swatches`): a strip of painted choices (gradients or a flat color), squircle tiles
   (`--msui-radius-md`, the root's corner shape), a concentric picked ring (`--msui-picked-ring` or the focus token,
   2 px at a 2 px offset), keyboard as a radio group, tooltips, wrapping by whole tiles.
4. **Caption with value** (a form row variant or a small component): a muted caption naming the control and its
   current value strong ("Type **Cartoon**"), above a strip.
5. **A select with a params button** (`ParamsForm`, mapped params): the select listing every choice and, beside it, a
   tune icon button that opens that choice's params in place below the row (the row above never moves).
6. **Sliders with value and unit** (`ParamsForm` numeric with a slider): the value in the trailing column with its unit
   ("100%", "1.00×"), from the param's definition or a format option; the narrow form: below about 120 px of value
   column the track drops and the number stays, and labels go over their values.
7. **The canvas toolbar** (`components/toolbar`, `stage/toolbar`): the pill as in `target-toolbar.png`: icon buttons
   in groups split by hairlines, a corner triangle on a button with a menu, a badge on a button's corner (the picking
   level), press-and-hold or the triangle opening the menu; the menu as in `target-toolbar-menu.png` (icons, the
   current item picked, a muted group heading).
8. **The view header's kind word** (a muted word before the header actions, "Representation") and a **frame preview**
   only if it is generic enough (else leave it to the viewer and say so).
9. **Icons**: sizes by role across the above; check the type icons' optical weight.

For each: the component change, its story in `packages/ui` (beside its existing stories, light and dark), its spec
lines (the component's `_spec` or the foundations), its tests (quick lane; DOM tests `// @vitest-environment jsdom`),
the file headers per the root `AGENTS.md`, regenerated CSS (`pnpm --filter @molstar/ui run styles`). Then replace the
stand-ins in `packages/struct/storybook/src/_stories/design/support.tsx` and the examples with the real components,
and update the visual language's "Proposed additions" (now built) and `.v6/changelogs/ui-layout-fixes.md` (one bullet
per addition). Public additions are the author's to approve: he asked for this pass; keep every addition minimal and
say each in the report.

## Proof

Screenshot each target beside ours in the browser (Storybook at http://localhost:6007; never 6006, another session's),
light and dark, and say what still differs. Run: `npx tsc -p packages/ui/tsconfig.json --noEmit`,
`npx tsc -p packages/struct/storybook/tsconfig.json`, `npx biome check packages/ui packages/struct/storybook`,
`node packages/ui/scripts/css.mjs --check`, `pnpm test:unit packages/ui packages/struct/storybook`, and
`npx prettier --check` on changed Markdown and MDX.

## Report

Per target: what changed (files), the side-by-side verdict, what still differs and why; the public API added; the
check results.
