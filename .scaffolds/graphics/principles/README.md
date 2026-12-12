# graphics: the principles here

`@molstar/graphics` (`packages/graphics`) is Mol\*'s drawing layer: the canvas, its passes, the GL layer (WebGL and
WebGPU), geometries, renderables and representations. `.scaffolds/graphics/` is its instance of the principles package,
and this README is the manifest the `principles-router` skill reads. It governs `packages/graphics/` (its code, `_spec/`
and tests) and `.scaffolds/graphics/`; the rest of the repository follows its root `AGENTS.md` and `.v6/`, which win
where both speak about the same thing. Where a work here changes `@molstar/model` (no scaffold of its own), that change
follows `packages/model/_spec/` and the root rules, and this manifest's adaptations.

**`.scaffolds/graphics/` is a development scaffold**, kept, and never cited by code ([../../AGENTS.md](../../AGENTS.md)).

## Provenance

The package is `.scaffolds/principles/`, shared with the other scaffolds, as it stands on 2026-12-12 (`master` at
`f2754607c`). An update is a re-sync of the shared package, never a fork here.

## Folder map

| The package says | Here |
|---|---|
| `.principles/` | `.scaffolds/principles/` |
| `.design/`, `.sources/`, `.records/` | `.scaffolds/graphics/design/`, `.scaffolds/graphics/sources/`, `.scaffolds/graphics/records/` |
| `.execution/`, `.tmp/` | `.scaffolds/graphics/execution/` (committed and kept, never cited from outside), `.scaffolds/graphics/tmp/` (gitignored) |
| `_spec/` | `packages/graphics/_spec/` (one file an area: `effects.md` stands; the others written by the lanes that build them) |
| skills linked from `.agents/skills/` | not linked: the skill files are read directly ([../AGENTS.md](../AGENTS.md)) |
| the checks: id, path, merge | `node .scaffolds/principles/_checks/<check>.ts --package .scaffolds/principles --instance .scaffolds/graphics` ([../AGENTS.md](../AGENTS.md), Checks) |

## Modules

The router picks from the "Read before" column.

### From the package

| Module | Kind | Read before | Covers |
|---|---|---|---|
| [_core](../../principles/_core/README.md) | rule set | any non-trivial work (the `principles` skill loads it) | how the principles work and how work is run |
| [architecture](../../principles/architecture/README.md) | rule set | the public API (params, events, representation state), performance | API surfaces, performance and its guards |
| [testing](../../principles/testing/README.md) | rule set | tests, guards, drawing tests | test tiers (here the repository's lanes) |

### The project's own

None.

## Adaptations

What is graphics' and in force now. The package's rules hold as written except where a line here says how it applies
them.

- **ui**, **representations**, **queries**: not read by default; the package draws through its own GL layer, holds no
  view models and no query language. A design that adds a param a person sets (a control in an app) reads **ui**'s
  rules on names.
- **Invariant from its hosts** {#graphics-host-invariant}: a need a host measured enters as the package's general
  mechanism, named for what it does, with its own test; no host's name, data, branch or folder in the code, tests,
  specs, designs or this scaffold. Why: the package is every app's, and a host's word in it is one every other app
  reads around.
- **On its own terms**: the designs say what the package is and does; a spec holds a rule and its reason, with no
  history and no host. A figure a host measured stays in the sources and the commit message; the test holds its own.
- **Drawing shown where it must be** (tightens §performance-tested's tiers): what is shown by a pixel or a GPU buffer
  is a WebGPU case on Dawn (skipped without it, required in its CI job; the cases live in
  `packages/plugin/headless/src/_test/webgpu-*.test.ts`, the package that holds the `webgpu` peer) or a native GL
  case, the fewest cases; the rest
  in the quick lane; a time is `itWithin` (heavy with its bound). Why: a fresh device compiles its pipelines, a third of
  a second for one, so a drawing case is medium unless one case is its quick representative.
- **A leak's test counts what it holds** {#graphics-counted-resources}: a fix of a leak of GPU resources proves it by
  the device's creations minus destructions returning to their baseline over N cycles, on the backend that leaked.
  Why: a pass's resources are released by state another part sets; only the count shows a path that forgets it.
- **A per-interaction cost is bounded by what changed** {#graphics-cost-by-change}: a hover, a mark, a member made or a
  value written costs what it touches, not the store's size; the lane's test proves it by a doubling of the store (the
  same call count or bytes touched) in the quick lane, and the time under the heavy lane. Why: a large store makes a
  pass over every slot a long task on every pointer move.
- **Public API asked first**: a param, an event's field, an exported function or a changed meaning of one is a Gate 0
  question with a recommendation; a v5 API changed is recorded in `.v6/plans/breaking-v6-changes.md` with the change.
- **The checks' scope** (`--allow`, `file-size.json`): the folders the works touch (`repr/particles/`,
  `gl/compute/sphere-raster*`, the text shaders and geometry, `canvas3d/` controls, helper, marking, `canvas3d.ts`);
  another folder joins with a work that builds in it. Why: the scaffold is partial.
- **Followups** (§followups) go to the open work folder's `state.md`, then to `packages/graphics/TODO.md` at its close.
- **Headers**: the Mol\* header with the year and `@author` lines; otherwise the root `AGENTS.md` rule.
- **Lane models** (§model-per-task): the strong model for the page store, the sphere raster, marking and shaders and
  their reviews; the fast model for params, events and spec folds.
- **A fold-back at every close** (tightens §reconcile-before-merge): every close writes `foldback.md` with the author's
  decision on its own line. This run's slices close without one (the author, 2026-12-12: "i think we can skip foldbacks
  for this run; this is fairly routine stuff"): their `foldback.md` records that decision alone, as "not merged".

## Open items

The open work folder's `state.md` (§followups).
