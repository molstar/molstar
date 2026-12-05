# Brief: review the mocks against the patterns (four lanes)

Model: Sonnet. Base: the working tree of `struct-viewer` (shared checkout, other lanes at work). One lane per group of
mock folders, all at once; never touch another lane's folders, `support/`, `patterns/`, the drafts or `packages/ui`. Do
not stage or commit.

## Why

The author keeps finding spacing and alignment errors in the mocks: each composes its panels its own way. The patterns
(`packages/struct/storybook/src/_stories/patterns/`, Struct\* › Viewer › Design › Patterns) are now the one reference,
each proven by measurement. The author: "you know all these UX rules, so you should apply them". A lane finds every
difference from the patterns and fixes it, without being shown it.

## Read first

1. `packages/struct/storybook/src/_stories/patterns/README.md`: the patterns, and **the checklist** (10 steps). It is
   your proof.
2. The patterns' code for the ones your mocks use (`panel.tsx`, `inspector.tsx`, `scene.tsx`, the stories): a mock
   composes these the same way; where a mock sets its own padding, gap, type, hover or selected style, or draws a
   control by hand (a color dot, a check), replace it with what the pattern uses (`ViewRow` `plain`/`content`,
   `ColorTile`, `Tree`, `ViewToolbar`'s unwrapped first child, `.msui-block`, `rowState`, …).
3. [mocks-rules.md](mocks-rules.md) (binding: a mock is a reference; `@molstar/ui` only; never invent a field) and
   `../drafts/visual-language.md` (B1–B11).

## The lanes

Folders under `packages/struct/storybook/src/_stories/mocks/`:

1. **Scene, StateTree, Volume**
2. **Sequence, Selection, StagePane**
3. **Snapshots, Presets, Help, Commands**
4. **Home, Settings, History, Export, Shell**

## Rules

- Change layout and composition, not behaviour; keep every story and its notes true (update `check:` lines you change).
- A difference you cannot fix without `@molstar/ui` (a missing prop, a component's own spacing): do not edit
  `packages/ui`; write it in your report as "ui:" with the measurement, and leave the mock as close as it can be.
- Storybook is at http://localhost:6007 and reloads on every save (other lanes too): run measurements from a page that
  does not reload (`http://localhost:6007/index.json`), loading each story in an iframe you create there, or with
  headless Chromium. Never 6006. Close any tab you open.

## Proof

```sh
npx tsc -p packages/struct/storybook/tsconfig.json      # no errors in your folders
npx biome check packages/struct/storybook/src/_stories/mocks/<Folder> ...
```

Then the checklist, every step, over every story of your folders, in light and dark (`&globals=theme:dark`): the sweep
([`../tools/align-sweep.js`](../tools/align-sweep.js), pasted into a Storybook tab's console, or built with
`npx esbuild --minify-whitespace` first) empty; the column, trailing, scrollbar, nothing-moves, hover/state, picked and cut-text
measurements by script, their numbers in the report.

## Report

Per mock: what differed from the patterns (the measurement before) and what you changed (after); every "ui:" line; the
check outputs; what you did not check.
