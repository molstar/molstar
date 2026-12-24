# workspace: the principles here

`.scaffolds/workspace/` is the instance of the principles package for the v6 workspace as a whole: the package layout and its checks (`scripts/workspace/`), the builds (`scripts/esbuild/`, `scripts/distribution.mjs`), the test lanes (`vitest.config.ts`, `test-harness/`), the consumer smoke checks (`smoke/`) and the release, and this README is the manifest the
`principles-router` skill reads. The rest of the repository follows its root `AGENTS.md`, which wins where both speak
about the same thing.

**`.scaffolds/workspace/` is a development scaffold**, kept, and never cited by code ([../../AGENTS.md](../../AGENTS.md)).

## Provenance

The package is `.scaffolds/principles/`, shared with the other scaffolds, as it stands on 2026-12-19. An update is a
re-sync of the shared package, never a fork here.

## Folder map

| The package says | Here |
|---|---|
| `.principles/` | `.scaffolds/principles/` |
| `.design/`, `.sources/`, `.records/` | `.scaffolds/workspace/design/`, `.scaffolds/workspace/sources/`, `.scaffolds/workspace/records/` |
| `.execution/`, `.tmp/` | `.scaffolds/workspace/execution/` (committed and kept, never cited from outside), `.scaffolds/workspace/tmp/` (gitignored) |
| `_spec/` | the root `AGENTS.md` and the v6 docs' contributing pages (`apps/docs/src/content/docs/v6/`) |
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
