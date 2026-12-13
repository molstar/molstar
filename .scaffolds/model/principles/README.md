# model: the principles here

`@molstar/model` (`packages/model`) is Mol\*'s molecular data without graphics. `.scaffolds/model/` is its instance of
the principles package, and this README is the manifest the `principles-router` skill reads. It governs
`packages/model/` (its code, `_spec/` and tests) and `.scaffolds/model/`; the rest of the repository follows its root
`AGENTS.md` and `.v6/`, which win where both speak about the same thing.

**`.scaffolds/model/` is a development scaffold**, kept, and never cited by code ([../../AGENTS.md](../../AGENTS.md)).

## Provenance

The package is `.scaffolds/principles/`, shared with the other scaffolds, as it stands on 2026-12-12 (`master` at
`f2754607c`). An update is a re-sync of the shared package, never a fork here.

## Folder map

| The package says | Here |
|---|---|
| `.principles/` | `.scaffolds/principles/` |
| `.design/`, `.sources/`, `.records/` | `.scaffolds/model/design/`, `.scaffolds/model/sources/`, `.scaffolds/model/records/` |
| `.execution/`, `.tmp/` | `.scaffolds/model/execution/` (committed and kept, never cited from outside), `.scaffolds/model/tmp/` (gitignored) |
| `_spec/` | `packages/model/_spec/` (one file an area; particle lists in `model.md` section 5 and `formats.md` section 3) |
| skills linked from `.agents/skills/` | not linked: the skill files are read directly ([../AGENTS.md](../AGENTS.md)) |
| the checks: id, path, merge | `node .scaffolds/principles/_checks/<check>.ts --package .scaffolds/principles --instance .scaffolds/model` ([../AGENTS.md](../AGENTS.md), Checks) |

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

What is model's and in force now. The package's rules hold as written except where a line here says how it applies
them.

- **ui**, **representations**, **queries**: not read by default; the slot lists hold no view and no tree spelling. A
  design that touches the query engine reads **queries**.
- **Invariant from its hosts** {#model-host-invariant}: a need a host or a drawing package brings enters as what the
  data says (a change between versions, an identity, a count), named for it, with its own test; no host's name, data,
  branch or folder in the code, tests, specs, designs or this scaffold. Why: the model is every consumer's, and it
  never depends on graphics.
- **A change between versions is classified once, by the model** {#model-change-classes}: a list's next version says
  what changed (added, removed, posed, …) so every consumer reads the same classes and none diffs the lists again.
  Why: two consumers diffing on their own disagree, and the diff is the cost a version step is meant to avoid.
- **Public API asked first**: a type's field, an exported function or a changed meaning of one is a Gate 0 question
  with a recommendation; a v5 API changed is recorded in `.v6/plans/breaking-v6-changes.md` with the change.
- **The checks' scope** (`--allow`, `file-size.json`): `src/model/particles/`, the area the works touch; another folder
  joins with a work that builds in it. Why: the scaffold is partial.
- **Followups** (§followups) go to the open work folder's `state.md`, then to `packages/model/TODO.md` at its close.
- **Headers**: the Mol\* header with the year and `@author` lines; otherwise the root `AGENTS.md` rule.
- **Lane models** (§model-per-task): the strong model for a change's classes and identities; the fast model for spec
  folds.
- **A fold-back at every close** (tightens §reconcile-before-merge): every close writes `foldback.md` with the author's
  decision on its own line. This run's slices close without one (the author, 2026-12-12: "i think we can skip foldbacks
  for this run; this is fairly routine stuff"): their `foldback.md` records that decision alone, as "not merged".

## Open items

The open work folder's `state.md` (§followups).
