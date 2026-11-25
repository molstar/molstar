# Struct\*: status

No Struct\* package is built yet. The designs are agreed (Gate 0, 2026-11-25) and the public API's high-level shape is
frozen (slice-0's GATE 1): the feature and edge-case catalogs, the UX principles and the visual language, the plugin,
its composition and every view, with their mocks and code mocks.

## Built

| Area | What stands | Read |
|---|---|---|
| scaffold | the instance, its manifest, the author's words | [principles/README.md](principles/README.md), [sources/author](sources/author/README.md) |
| designs | 24 designs, agreed as recommended, configurable when in doubt | [design/README.md](design/README.md) |
| engine baseline | the bare engine measured headless; the budgets and their fallback triggers | [design/plugin-context.md](design/plugin-context.md) (Performance) |
| `@molstar/ui`, `@molstar/core` | `run` by effect, field error, Back, reactive title, disabled reason, `inlineHtml`; the asset policy and archive bounds | [design/packages.md](design/packages.md) |
| mocks | every view's mock, the patterns and their checklist, two extensions' mocks, the code mocks (the public API as types) | `packages/struct/storybook` (Storybook `Struct*`) |

## Open

- None: `foundations` and `slice-0` are closed (their records in `records/`).

## Next

`slice-1`, the headless plugin (the slicing plan, in the foundations work folder): its first lane
`group` and `run`'s additions on `@molstar/ui`'s manager (commands.md, Running from a host).
