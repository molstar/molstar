# plugin: the principles here

`.scaffolds/plugin/` is the instance of the principles package for `@molstar/plugin` (`packages/plugin/core`), with `@molstar/plugin-ui` and `@molstar/plugin-headless` (`packages/plugin/{ui,headless}`), and this README is the manifest the
`principles-router` skill reads. The rest of the repository follows its root `AGENTS.md`, which wins where both speak
about the same thing.

**`.scaffolds/plugin/` is a development scaffold**, kept, and never cited by code ([../../AGENTS.md](../../AGENTS.md)).

## Provenance

The package is `.scaffolds/principles/`, shared with the other scaffolds, as it stands on 2026-12-19. An update is a
re-sync of the shared package, never a fork here.

## Folder map

| The package says | Here |
|---|---|
| `.principles/` | `.scaffolds/principles/` |
| `.design/`, `.sources/`, `.records/` | `.scaffolds/plugin/design/`, `.scaffolds/plugin/sources/`, `.scaffolds/plugin/records/` |
| `.execution/`, `.tmp/` | `.scaffolds/plugin/execution/` (committed and kept, never cited from outside), `.scaffolds/plugin/tmp/` (gitignored) |
| `_spec/` | `packages/plugin/core/_spec/` |
| skills linked from `.agents/skills/` | not linked: the skill files are read directly ([../AGENTS.md](../AGENTS.md)) |

## Modules

The router picks from the "Read before" column.

### From the package

| Module | Kind | Read before | Covers |
|---|---|---|---|
| [_core](../../principles/_core/README.md) | rule set | any non-trivial work (the `principles` skill loads it) | how the principles work and how work is run |
| [architecture](../../principles/architecture/README.md) | rule set | the public API (types, namespaces), performance | API surfaces, performance and its guards |
| [testing](../../principles/testing/README.md) | rule set | tests, guards | test tiers (here the repository's lanes) |

### The project's own

None.
