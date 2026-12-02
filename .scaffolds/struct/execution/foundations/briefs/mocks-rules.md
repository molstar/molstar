# Mock lanes: the rules every brief links

The standing rules for a lane that builds a design mock (`packages/struct/storybook/src/_stories/mocks/<Name>/`),
after the author played batch 1 (`sources/author`, "Mocks, batch 1" and "UX principles first"). A lane's own brief
names its mock and its drafts; these rules hold for all of them, beside [mocks-batch-1.md](mocks-batch-1.md)'s "Where
and how".

**A mock is a reference, not the source of truth** (the author, 2026-11-24): it shows a flow with fake data. The
drafts decide what the viewer does and `@molstar/ui` how it looks. Never invent behavior to fill a mock (a field, a
setting, a control the drafts do not name): where the drafts are silent, write the `question:` and draw the least.

## The visual language

Binding: Part B of the UX principles, [../drafts/visual-language.md](../drafts/visual-language.md) (B1 to B11, on
`@molstar/ui`'s foundations, `packages/ui/src/styles/_spec/README.md`). Read it before drawing anything; draw the
mock's views as its Defaults draw the inspector, the scene row, the selection summary and the export card. In short:

- **Only `@molstar/ui`'s components and classes** draw controls, rows and surfaces: `TextInput`, `NumberInput`,
  `Segmented`, `Select`, `Choices`, `Button`, `ParamsForm`, `ColorPicker`, `Expandable`, `SectionList`, `ActionFooter`,
  the view frame (`ViewStack`, `ViewHeading`, `ViewRow`, `ViewEmpty`, `ViewError`, `ViewToolbar`, `ViewFooter`), the
  shell, the stage, the command menu. A control or look that does not exist is a `gap:` note, never a hand-styled
  element; draw the plainest stand-in from existing components and say so.
- **Labels only where a control's content does not name it** (B1): no label on an icon strip, a swatch strip, a switch
  with its own text, a button; never a label repeating its title or section.
- **The grid, nothing touching** (B2): rows 24, strips 32, groups two units apart, the view's text column.
- **Titles say what the thing is now; folds neutral** with terse muted meta ("3 changed", or none) (B3).
- **One accent per surface**, for the primary action and the picked item; picked swatches by a thin ring, never a
  heavy box (B4).
- **A picked row is `@molstar/ui`'s selected row**: no accent edge, no rounded box around it (B6).
- **No boxes inside panels**; only what floats is rounded and elevated (B7).

## Proof

Before reporting:

1. **The lint-able subset** (visual-language.md, "The lint-able subset"), grepped over your folder:

   ```sh
   grep -nE '<(input|select|textarea|button)\b' <folder> -r
   grep -nE 'style=.*(border|border-radius|background|box-shadow|outline|padding|margin|font|color)' <folder> -r
   grep -n -- '--msui-accent' <folder> -r
   grep -nE '#[0-9a-fA-F]{3,6}\b|rgb\(' <folder> -r
   ```

   Each hit is replaced by a component, or is a data color, or is a layout-only style on a fixed region (`display`,
   `gap` from a token, a region's `width`/`height`), said in your report.
2. **The Visual checks** (visual-language.md, "Visual checks"), one line each for your mock: met, or a `gap:` note.
3. **The alignment sweep** (`../tools/align-sweep.js`): paste it into a Storybook tab's console and run
   `await sweep('struct-viewer-design-mocks-<your-mock>')`; the list is empty, or each line is fixed (`.msui-block` on
   the block; never a hand padding).
