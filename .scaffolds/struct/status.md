# Struct\*: status

`@molstar/struct-plugin` is built headless (slice-1). The designs are agreed (Gate 0, 2026-11-25) and the public API's high-level shape is
frozen (slice-0's GATE 1): the feature and edge-case catalogs, the UX principles and the visual language, the plugin,
its composition and every view, with their mocks and code mocks.

## Built

| Area | What stands | Read |
|---|---|---|
| scaffold | the instance, its manifest, the author's words | [principles/README.md](principles/README.md), [sources/author](sources/author/README.md) |
| designs | 24 designs, agreed as recommended, configurable when in doubt | [design/README.md](design/README.md) |
| engine baseline | the bare engine measured headless; the budgets and their fallback triggers | [design/plugin-context.md](design/plugin-context.md) (Performance) |
| `@molstar/ui`, `@molstar/core` | `run` by effect, field error, Back, reactive title, disabled reason, `inlineHtml`; the asset policy and archive bounds | [design/packages.md](design/packages.md) |
| `@molstar/struct-plugin` | the whole plugin headless: every area's models and commands, behaviors, sessions, MolViewSpec (drawn as in Mol\* and Prism, label clicks, audio) and SeqViewSpec, the extension host; minimal +140 kB over the engine, its bound full (G-12) | `packages/struct/plugin/_spec/README.md` |
| `@molstar/ui` playback | the playback bar (folded, placed by `viewerSpec.playback.place`), button links and balanced destinations in `Markdown` | `packages/ui/src/components/playback/_spec` |
| mocks | every view's mock, the patterns and their checklist, two extensions' mocks, the code mocks (the public API as types) | `packages/struct/storybook` (Storybook `Struct*`) |

## Open

- `foundations`, `slice-0`, `slice-1` closed (their records in `records/`). Carried to slice-2: `fixes.md`'s open
  items, the gaps G-1 … G-12.

## Next

`slice-2`, the default UI: its plan, loop and checklist in `execution/slice-2/`; Gate 0 first.
