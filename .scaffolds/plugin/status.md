# @molstar/plugin: status

`@molstar/plugin` is Mol\*'s plugin runtime, specified in `packages/plugin/core/_spec/`. This scaffold is partial and
new: it holds the v6 plans of composition and Response Data, both implemented.

## Built

| Area | What stands | Read |
|---|---|---|
| scaffold | the instance, its manifest, its checks | [principles/README.md](principles/README.md), [AGENTS.md](AGENTS.md) |
| composition | empty registries, entries, the default specs, snapshot checks, the import boundary, the slim target | [plans/design-plugin-composition.md](plans/design-plugin-composition.md), [plans/plugin-composition.md](plans/plugin-composition.md) |
| Response Data | `Download` and `ReadFile` give the bytes; the consumer picks the form | [plans/data-response.md](plans/data-response.md) |

## Covered and not covered

Covered: composition and Response Data. Not covered yet, each to join when a work builds in it: the rest of the
runtime, `@molstar/plugin-ui`, `@molstar/plugin-headless`.

## Open

| Work | Items | Where |
|---|---|---|
| composition | the migration-tool rules (`@molstar/migrate-6-cli`) | [plans/plugin-composition.md](plans/plugin-composition.md), section 5 |

## Next

None planned.
