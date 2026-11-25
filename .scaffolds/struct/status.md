# Struct\*: status

No package is built yet. The designs are agreed (Gate 0, 2026-11-25): the feature and edge-case catalogs, the UX
principles and the visual language, the plugin, its composition and every view, with their mocks and code mocks.

## Built

| Area | What stands | Read |
|---|---|---|
| scaffold | the instance, its manifest, the author's words | [principles/README.md](principles/README.md), [sources/author](sources/author/README.md) |
| designs | 24 designs, agreed as recommended, configurable when in doubt | [design/README.md](design/README.md) |
| mocks | every view's mock, the patterns and their checklist, two extensions' mocks, the code mocks (the public API as types) | `packages/struct/storybook` (Storybook `Struct*`) |

## Open

- None: `foundations` is closed (its record in `records/foundations/`).

## Next

The implementation slices (the author: "After we agree on the design, ux principles, etc, we should figure out how to
split the implementation into multiple slices"), batched by layer, three lanes at once, starting with `slice-0`: the
engine spike and the API freeze.
