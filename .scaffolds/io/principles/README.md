# io: the principles here

`@molstar/io` (`packages/io`) parses and writes file formats as plain data. `.scaffolds/io/` is its instance of the
principles package, and this README is the manifest the `principles-router` skill reads. It governs `packages/io/` (its
code, `_spec/` and tests) and `.scaffolds/io/`; the rest of the repository follows its root `AGENTS.md` and `.v6/`,
which win where both speak about the same thing.

**`.scaffolds/io/` is a development scaffold**, kept, and never cited by code ([../../AGENTS.md](../../AGENTS.md)).

## Provenance

The package is `.scaffolds/principles/`, shared with the other scaffolds, as it stands on 2026-12-14 (`master` at
`81016e152`). An update is a re-sync of the shared package, never a fork here.

## Folder map

| The package says | Here |
|---|---|
| `.principles/` | `.scaffolds/principles/` |
| `.design/`, `.sources/`, `.records/` | `.scaffolds/io/design/`, `.scaffolds/io/sources/`, `.scaffolds/io/records/` |
| `.execution/`, `.tmp/` | `.scaffolds/io/execution/` (committed and kept, never cited from outside), `.scaffolds/io/tmp/` (gitignored) |
| `_spec/` | `packages/io/_spec/` (`README.md`: the readers' contract and decisions; `cif.md`, `bgzf.md` an area each) |
| skills linked from `.agents/skills/` | not linked: the skill files are read directly ([../AGENTS.md](../AGENTS.md)) |
| the checks: id, path, merge | `node .scaffolds/principles/_checks/<check>.ts --package .scaffolds/principles --instance .scaffolds/io` ([../AGENTS.md](../AGENTS.md), Checks) |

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

## Adaptations

What is io's and in force now. The package's rules hold as written except where a line here says how it applies them.

- **ui**, **representations**, **queries**: not read by default; the package holds no view, no tree and no query.
- **Invariant from its hosts** {#io-host-invariant}: a need enters as what a format says and the reader does not, named
  for the format, with its own test; no host's name, data, branch or folder in the code, tests, specs, designs or this
  scaffold. Why: a reader is every consumer's.
- **What a reader does not read, it says** {#io-says-unread}: a mode, a record or a codec it does not read is an error
  or a count naming it, never another one's error and never dropped in silence. Why: a caller cannot tell a file with
  nothing in it from one the reader passed over.
- **A fixture is made in the test**, the format's bytes written by hand where the format is small; a real file only
  from `data/examples`. Why: the test says which bytes matter, and reaches no network.
- **A dependency is asked first**: a codec or a decoder from outside (its size, licence, whether it holds a binary) is
  a Gate 0 question. Why: the package depends on `@molstar/core` alone, and every app pays for what it adds.
- **Public API asked first**: a record's field, an exported function or a changed meaning of one is a Gate 0 question
  with a recommendation; a v5 API changed is recorded in `.v6/plans/breaking-v6-changes.md` with the change.
- **The checks' scope** (`--allow`, `file-size.json`): the folders the works touch; another joins with a work that
  builds in it. Why: the scaffold is partial.
- **Followups** (§followups) go to the open work folder's `state.md`, then to `packages/io/TODO.md` at its close.
- **Headers**: the Mol\* header with the year and `@author` lines; otherwise the root `AGENTS.md` rule.
- **Lane models** (§model-per-task): the strong model for a format's bytes and codecs; the fast model for spec folds.
- **A fold-back at every close** (tightens §reconcile-before-merge): every close writes `foldback.md` with the author's
  decision on its own line.

## Open items

The open work folder's `state.md` (§followups).
