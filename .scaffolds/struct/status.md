# Struct\*: status

`@molstar/struct-plugin` is built headless (slice-1); `@molstar/struct-viewer`, every view's first version on the real
plugin, and `apps/struct-viewer` are built (slice-2). The designs are agreed (Gate 0, 2026-11-25) and the public API's
high-level shape is frozen (slice-0's GATE 1).

## Built

| Area | What stands | Read |
|---|---|---|
| scaffold | the instance, its manifest, the author's words | [principles/README.md](principles/README.md), [sources/author](sources/author/README.md) |
| designs | 24 designs, agreed as recommended, configurable when in doubt; the features table marks what is built | [design/README.md](design/README.md), [design/features.md](design/features.md) |
| engine baseline | the bare engine measured headless; the budgets and their fallback triggers | [design/plugin-context.md](design/plugin-context.md) (Performance) |
| `@molstar/ui`, `@molstar/core` | the patterns every view uses (forms, rows, sections, the shell's chrome, the layout rules, strips and selects, reordering) | [design/packages.md](design/packages.md) |
| `@molstar/struct-plugin` | the whole plugin headless: every area's models and commands, behaviors, sessions, MolViewSpec and SeqViewSpec, the extension host, a selection of any kind; minimal +145.9 of +147 kB over the engine | `packages/struct/plugin/_spec/README.md` |
| `@molstar/struct-viewer` | the shell, the stage and every view (Home, Scene, Selection, Snapshots, Export, History and Log, Settings, Help, the command menu, the sequence band, the state tree, volumes, particles), the places with a stand-in; v5's load and state actions run against v5's builders; the layout check over every story | `packages/struct/viewer/_spec/README.md` |
| `apps/struct-viewer` | the default composition as an app and a single file; start 4,914,127 of 4,930,000 B | `packages/struct/viewer/_spec/README.md` (The app) |
| Storybook | `Viewer/*` stories for every view (every mock retired), the patterns, the design pages | `packages/struct/storybook` (Storybook `Struct*`) |

## Open

- `foundations`, `slice-0`, `slice-1`, `slice-2` closed (their records in `records/`).
- Slice-3's extensions (Scene's other rows, Assembly symmetry, the command language, Model Archive, video export).
- Slice-4's list: slice-2's `fixes.md` Open, CLIPPING-3, HIST-LOG-2, GATE 2, the novice pass, the measurements (with the
  edge cases' outcomes), GATE 3 (the author uses the app); `packages/sequences` deleted with Prism; CLIPPING-2's section
  into the designs; `models.session.summary`. `packages/struct/TODO.md` for the rest.

## Next

`slice-3`, the first extensions: its plan, loop and checklist in `execution/slice-3/`; Gate 0 passed.
