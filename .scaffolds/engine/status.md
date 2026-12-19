# @molstar/engine: status

`@molstar/engine` is Mol\*'s plugin engine, specified in `packages/engine/core/_spec/`. This scaffold is partial and
new: it holds the v6 plans of composition and Response Data, both implemented.

`PluginContext` and the v5 app layer (behaviors, app-level managers, layout, commands, the default spec) live in the
engine for 6.x, with the state tree and transforms both stacks share: Struct\* (`@molstar/struct-plugin`) and the
classic UI (`@molstar/plugin-ui-v5`, `@molstar/viewer-v5`). v7 reconciles them: what is engine, what is the v5 plugin.
Until then, what only Struct\* needs goes in `@molstar/struct-plugin`, not here.

## Built

| Area | What stands | Read |
|---|---|---|
| scaffold | the instance, its manifest, its checks | [principles/README.md](principles/README.md), [AGENTS.md](AGENTS.md) |
| composition | empty registries, entries, the default specs, snapshot checks, the import boundary, the slim target | [plans/design-plugin-composition.md](plans/design-plugin-composition.md), [plans/plugin-composition.md](plans/plugin-composition.md) |
| Response Data | `Download` and `ReadFile` give the bytes; the consumer picks the form | [plans/data-response.md](plans/data-response.md) |

## Covered and not covered

Covered: composition and Response Data. Not covered yet, each to join when a work builds in it: the rest of the
runtime, `@molstar/plugin-ui-v5`, `@molstar/engine-headless`.

## Open

| Work | Items | Where |
|---|---|---|
| composition | the migration-tool rules (`@molstar/migrate-6-cli`) | [plans/plugin-composition.md](plans/plugin-composition.md), section 5 |

## Next

None planned.
