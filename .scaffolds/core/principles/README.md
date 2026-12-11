# core: the principles here

`@molstar/core` (`packages/core`) is Mol\*'s base layer, under every other package; its `repr` folder is the tree core
every language on it is spelled in. `.scaffolds/core/` is its instance of the principles package, and this README is
the manifest the `principles-router` skill reads. It governs `packages/core/` (its code, `_spec/` folders and tests)
and `.scaffolds/core/`; the rest of the repository follows its root `AGENTS.md` and `.v6/`, which win where both speak
about the same thing. The changes it makes to `repr`'s composers (Seq\*, Struct\*'s plugin, `@molstar/io`) follow
those packages' own scaffolds and specs.

**`.scaffolds/core/` is a development scaffold**, kept, and never cited by code ([../../AGENTS.md](../../AGENTS.md)).

## Provenance

The package is `.scaffolds/principles/`, shared with the other scaffolds, as it stands on 2026-12-08 (`master` at
`edf9a5668`). An update is a re-sync of the shared package, never a fork here.

## Folder map

| The package says | Here |
|---|---|
| `.principles/` | `.scaffolds/principles/` |
| `.design/`, `.sources/`, `.records/` | `.scaffolds/core/design/`, `.scaffolds/core/sources/`, `.scaffolds/core/records/` |
| `.execution/`, `.tmp/` | `.scaffolds/core/execution/` (committed and kept, never cited from outside), `.scaffolds/core/tmp/` (gitignored) |
| `_spec/` | `packages/core/src/<area>/_spec/README.md`; for `repr`, `packages/core/src/repr/_spec/README.md` |
| `lib/repr/*` (the package's example family) | `packages/core/src/repr/*`, one entry per folder (`@molstar/core/repr/tree`, …) |
| skills linked from `.agents/skills/` | not linked: the skill files are read directly ([../AGENTS.md](../AGENTS.md)) |
| the checks: id, path, merge | `node .scaffolds/principles/_checks/<check>.ts --package .scaffolds/principles --instance .scaffolds/core` ([../AGENTS.md](../AGENTS.md), Checks) |

## Modules

The router picks from the "Read before" column.

### From the package

| Module | Kind | Read before | Covers |
|---|---|---|---|
| [_core](../../principles/_core/README.md) | rule set | any non-trivial work (the `principles` skill loads it) | how the principles work and how work is run |
| [representations](../../principles/representations/README.md) | rule set | every part of `repr`: values, identity, hashes, addresses, codecs, patches, merge, definitions | declarative trees, round-trip equality, bulk data as columns, identity and Merkle hashing, ops by id, transactions, validators |
| [architecture](../../principles/architecture/README.md) | rule set | the public API, issue codes, performance | API surfaces, stable error codes, performance and its guards |
| [testing](../../principles/testing/README.md) | rule set | tests, conformance suites, guards | test tiers (here the repository's lanes), conformance suites as data |

### The project's own

None.

## Adaptations

What is core's and in force now. The package's rules hold as written except where a line here says how it applies
them.

- **ui**, **queries**: not read by default; core draws nothing and holds no query language. A design that touches the
  address grammar's forms reads **queries**.
- **architecture**: `@molstar/core` plays `lib/core/` (§lib-core-base): no dependency outside itself, imports one way
  inside `repr` (its spec's first section). The root package rules win where they differ.
- **Invariant from the language layer** {#language-invariant}: what enters `repr` is a mechanism of the tree any
  language uses (a value, a spelling, an op, a pass); a language's heads, words, namespaces, defaults and kernel
  versions stay in the language. A need from one language enters as the generic mechanism behind it, named so a
  third language with a different domain reads it right. Why: `repr` is the shared tree of every language on it, and
  one language's word in it is a word every other must work around.
- **On its own terms** {#core-own-terms}: the designs, specs and tests say what `repr` is and does; an idea's origin
  is said in words in the sources table only, never as another project's path, file, design name or quote. Why: the
  work is independent of the projects it reads. The spec holds a rule and its reason: no composer's or language's name, no history
  ("now", "was", "before"), no figure a test holds; those go in the commit message and the test. Why: slice-1's spec
  read found all three, and a spec read as history is read as a plan.
  A spec split into files keeps each rule once, in the file of its area; another file points to it by file, section
  and lead, and every cross-reference names its file. Why: slice-2's split left six rules stated twice or three times
  (one pair differing) and 13 bare section names into another file.
- **A walk over shared values costs its objects** {#core-once-an-object}: a walk over a tree or a value (count, hash,
  key, normalize, fill, judge) reads a value held at many places once an object, and the change that adds it proves it
  with a doubling (2^n places, in memory and in written text): a call count or object identity in the quick lane, a
  time bound in the heavy. Why: slice-2 found seven walks by place in four lanes and two reads, each by a reader's
  doubling, none by the lane's own tests.
- **Identity is pinned** {#identity-pinned}: the pinned hash test stands; a tree that uses none of a change's values
  keeps its hash, and a change that moves any stored hash is a hash version, asked of the authors with its
  migration. Why: revisions, caches and stored patches are named by `hashNode`.
- **Every spelling runs the conformance suite** (with §conformance-suites): a value or a node shape `repr` gains is a
  case of `codec/conformance.ts` in the change that adds it, and every codec passes it, or declares what it elides.
  Why: equal hashes across spellings is what a spelling promises.
- **Every op runs the patch suite** (with §conformance-suites): an op `repr` gains is a case of `patch/conformance.ts`
  with its inverse, and diff's and merge's laws stay seeded property tests. Why: the laws are what the holders rely
  on.
- **Performance tiers**: quick representatives in the quick lane, throughput and scaling in the heavy lane
  (`itWithin`), the shared harness's guards by hand at checkpoints; a path a design names has its row in the plan's
  Measurements before the lane that changes it.
- **New in v6, never released** {#repr-unreleased}: `@molstar/core/repr` has no v5 counterpart, so a change to it is
  no break: nothing goes into `.v6/plans/breaking-v6-changes.md`, no shim or deprecated alias is kept, and its composers
  (Seq\*, Struct\*'s plugin, `@molstar/io`, `cli/seq-render`) move in the same change. An API change is still a design
  decision, agreed in its design; a user-facing addition gets its `.v6/changelogs/` entry. Why: the authors,
  2026-12-08, slice-1's Gate 0: "agree the rest as recommended".
- **No mocks, no novice pass**: core draws nothing; a design's examples are compiled types and conformance cases, and
  `## Defaults` is cut where nothing is drawn (the defaults-designed check reads Consequences for drawn words).
- **The checks' scope** (`--allow`): `paths-check` reads `.scaffolds/core/` and `packages/core/src/repr/`, and
  `file-size` the latter, the scaffold's work; core's other folders join with a work here. Why: core's path-handling
  tests name `/tmp` and `C:/` paths on purpose (`util/_test/data-source.test.ts`, `util/_test/file-url.test.ts`,
  `util/assets-policy.ts`, `util/internal/fs.ts`), and another scaffold's work folders are its own to check.
- **Followups** (§followups) go to the open work folder's `state.md`, then to `packages/core/TODO.md` (a `repr`
  section) once the first slice closes.
- **Headers**: the Mol\* header with the year and `@author` lines; otherwise the root `AGENTS.md` rule.
- **Lane models** (§model-per-task): the strong model for identity, codecs and patches and their reviews; the fast
  model for spec folds and scoped fixes.
- **A fold-back at every close** (tightens §reconcile-before-merge): every close writes `foldback.md` with the
  authors' decision on its own line.

## Open items

The open work folder's `state.md` (§followups).
