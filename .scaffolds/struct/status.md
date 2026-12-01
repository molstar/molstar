# Struct\*: status

`@molstar/struct-plugin` is built headless (slice-1); `@molstar/struct-viewer`, every view on the real plugin, and
`apps/struct-viewer` are built (slice-2), with the first extensions (slice-3) and two fix rounds (slice-4, slice-5). The designs are agreed (Gate 0, 2026-11-25) and the public API's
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

- `foundations`, `slice-0` … `slice-5` closed (their records in `records/`).
- Slice-6 (`execution/slice-6/plan.md`, at its Gate 0): the author's second review fixed (`execution/slice-5/review.md`),
  the tests reconciled, v5's 12 missing extensions, the hosts, `models.session.summary`, the TODOs'
  v5 gaps, the measurements at full size.
- The sequence loci: a separate PR with its own careful review, outside the slices.
- Slice-7: Prism removed with `packages/ai` and `packages/sequences` (the old Seq*), the extensions' Prism parts; then
  Seq* next renamed (`@molstar/seqx-*` → `@molstar/seq-*`, Storybook's `Seq* (next)` → `Seq*`).

## Next

`slice-6`: its Gate 0 (the plan's four questions), then TESTS alone, then the review's lanes two at a time.
