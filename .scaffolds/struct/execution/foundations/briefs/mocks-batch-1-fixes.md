# Brief: batch 1, the fixes after the author's play (six lanes)

Model: Sonnet (fast). Base: the working tree of `struct-viewer` (shared checkout). One lane per mock folder, all at
once. Read, in order: [mocks-rules.md](mocks-rules.md) (binding) and the visual language it points at
(`drafts/visual-language.md`, Part B of the UX principles: labels, spacing, emphasis, folds, the Visual checks),
[mocks-batch-1.md](mocks-batch-1.md) ("Where and how", "Checks", "Report"), the author's words at the end of
`.scaffolds/struct/sources/author/README.md` ("Mocks, batch 1"), and the revised drafts named below
(`.scaffolds/struct/execution/foundations/drafts/`). Rework your mock in place; keep what still holds; delete stories
that no longer match the drafts; never touch another lane's folder or `support/`. Do not stage or commit.

Every lane: replace every raw control and hand-styled row or surface with `@molstar/ui` components (mocks-rules.md),
then the lane's own changes. **Since the polish pass** (`briefs/ui-polish.md`), use: `Expandable` wells (as the Settings
view) with `footer` for a section's actions (reset left, the primary right, `ActionFooter` inside); `Segmented` full
width with `label` (drawn by `Caption`, value strong) and `valueLabel`; `Swatches` for painted theme tiles; `Caption`;
`ParamsForm` with `units` and its narrow form; `ToolbarItem.badge` and menus; a view's `kind`. The Storybook page
`Struct*/Viewer/Design/Visual language` (`packages/struct/storybook/src/_stories/design/visual-language.stories.tsx`)
shows each in a worked example (the inspector, the toolbar, a scene row, the selection summary, the export card): copy
those patterns, never hand-draw what they show. Search `packages/ui/src` before writing any style; a style the mock
still needs is a `gap:` note, not CSS in the mock.

1. **Shell** (`mocks/Shell/`; views.md Shell, extensions.md stage pane place, ux-principles.md 12): the stage pane opens
   **in the rightmost panel's place** (with its tabs when several and a way back to the panel) or **pops out floating**
   over the canvas (movable, resizable, `viewerSpec.stagePane.floating`), never a third column; compact: a sheet.
   Stories: Desktop, Empty, Pane in the panel's place, Pane floating, Card, Compact, Landscape phone, Embedded.
2. **Scene** (`mocks/Scene/`; views.md Scene and the inspector's form, ux-principles.md 12): the picked row in
   `@molstar/ui`'s selected state (remove the accent edge and the sunken box); the inspector as the visual language's
   worked example (title and kind, `Caption` over the type strip, `Swatches`, units on sliders, a select per choice with
   its params button); everything else as is.
3. **Selection** (`mocks/Selection/`; views.md Selection, selection.md "Acting on the selection", ux-principles.md): the
   Selection panel is the selection plus the actions on it: a summary block on top (Mol\* words, per structure; the
   history and named selections in the summary's menu; the empty hint per mode with "Select on the canvas"), then folded
   action sections (Color, transparency, glow with Apply and the layers list; Show as; Make a component; Measure and
   label; Clipping; Superpose; Focus and Keep this view), each Apply running its command with `{ selection: true }` as
   the target. The selection bar on the canvas is the quick subset and its More opens the matching section. Keep the
   gestures, Restore and the atom menu.
4. **Commands** (`mocks/Commands/`; commands.md, ux-principles.md 12): the controls only; behavior as is.
5. **Export** (`mocks/Export/`; views.md Export, canvas.md, extensions.md export output place): **rework**: the export
   card in the panel's place has **Image | Animation** on top (`Segmented` with icons and words); the **shared frame**
   drawn on the fake canvas itself (outside dimmed, size and aspect, the crop box dragged on the canvas, its size
   readout), size presets with Custom and Print; then the output's own options (Image: format, transparent, axes, scale,
   legend, an Auto-crop chip on the preview; Animation: the animation and its params, duration, frame rate, format,
   quality: the video export extension's output); the well's `footer` (Image: reset, the size readout, Copy and
   Download; Animation: Render with progress and Cancel); a Camera fold. No session section (saving is a file action).
   Stories: Image, Animation, Print size, Crop on the canvas, Huge (tiled), Narrow.
6. **StagePane** (`mocks/StagePane/`; extensions.md stage pane place, views.md): the PAE pane **in the panel's place**
   (tabs, Back to the panel) and **floating** over the fake canvas (drag, resize, kept inside the stage), never a
   column; the plot's behavior as is. Stories: In the panel's place, Floating, Two plots, Empty, Fetch fails, Phone
   sheet.

Report as mocks-batch-1.md says, plus the grep proof and the Visual checks (mocks-rules.md, Proof).
