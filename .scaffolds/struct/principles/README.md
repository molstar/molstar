# struct: the principles here

Struct\* is the structure module of Mol\* v6 (`packages/struct/*`); its first part is the viewer: a headless plugin,
its default UI and the default composition. `.scaffolds/struct/` is its instance of the principles package, and this
README is the manifest the `principles-router` skill reads. It governs `packages/struct/`, `apps/struct-viewer/`, the
Struct\* entry points of the extensions (`packages/extensions/*/src/struct-*`) and `.scaffolds/struct/`; the rest of the
repository follows its root `AGENTS.md` and `.v6/`, which win where both speak about the same thing.

**`.scaffolds/struct/` is a development scaffold**, kept, and never cited by code ([../../AGENTS.md](../../AGENTS.md)).

## Provenance

The package is `.scaffolds/principles/`, shared with the other scaffolds, as it stands on 2026-11-24 (re-synced from
upstream at `c1ccd14`, 2026-11-23), plus its `queries` module, a local addition moved from Seq\*'s instance on 2026-11-25 (Gate 0, 6). The three patterns of `queries/` (`bootstrap-patterns/`) are directional (sketch-shaped) until upstream accepts and hardens them, and a re-sync of the package must keep `queries/` until upstream has it. An update is a re-sync of the shared package, never a fork here.

## Folder map

| The package says | Here |
|---|---|
| `.principles/` | `.scaffolds/principles/` |
| `.design/`, `.sources/`, `.records/` | `.scaffolds/struct/design/`, `.scaffolds/struct/sources/`, `.scaffolds/struct/records/` |
| `.execution/`, `.tmp/` | `.scaffolds/struct/execution/` (committed and kept, never cited from outside), `.scaffolds/struct/tmp/` (gitignored) |
| `_spec/` | each package's own `_spec/`, as everywhere in Mol\* |
| skills linked from `.agents/skills/` | not linked: the skill files are read directly ([../AGENTS.md](../AGENTS.md)) |
| the checks: id, path, merge | `node .scaffolds/principles/_checks/<check>.ts --package .scaffolds/principles --instance .scaffolds/struct` ([../AGENTS.md](../AGENTS.md), Checks) |

## Modules

The router picks from the "Read before" column.

### From the package

| Module | Kind | Read before | Covers |
|---|---|---|---|
| [_core](../../principles/_core/README.md) | rule set | any non-trivial work (the `principles` skill loads it) | how the principles work and how work is run |
| [architecture](../../principles/architecture/README.md) | rule set | packages, ports, the plugin context, wiring, errors, commands, performance | ports, API surfaces, composition root, error codes, commands, performance |
| [representations](../../principles/representations/README.md) | rule set | the session format, the state tree, ids, snapshots, translation from v5 | declarative state as trees; committed vs transient; addresses, hashing; encodings |
| [ui](../../principles/ui/README.md) | rule set | the viewer's models and views, mocks, Storybook | frontend state and logic, design system and Storybook, views as representations |
| [testing](../../principles/testing/README.md) | rule set | tests, guards, conformance suites | test tiers (here the repository's lanes), conformance library |
| [queries](../../principles/queries/README.md) | rule set | the target language, selections, MolViewSpec selectors, locators, coordinate spaces | query DSLs, the semantic layer (concepts, spaces, mappings), embedded languages |

### The project's own

None.

## Adaptations

What is Struct\*'s and in force now. The package's rules hold as written except where a line here says how Struct\*
applies them.

- **workspace**, **layout**: not adopted (removed from the shared package); the root `AGENTS.md` and `check:workspace`
  govern the toolchain, tree and package rules.
- **architecture**: `packages/{core,io,model,graphics}`, `packages/ui` and the library parts of `packages/plugin` play
  `lib/`; Struct\* is the product (`packages/struct/*`), `apps/struct-viewer` its composition root. The root package
  rules win where they differ.
- **The plugin is headless** {#headless-plugin}: every model, manager and command of `@molstar/struct-plugin` runs in
  Node with no DOM; the viewer's UI is a thin layer of views over its models and commands, and a host can replace it
  whole. Why: the author's "the whole plugin should work headlessly with UI being a thin layer".
- **Composable** {#composable-plugin}: the plugin is composed from a spec (§one-composition-root); every feature,
  extension and panel is an entry a spec includes or leaves out, and a minimal composition loads and draws a structure
  with none of the optional ones. Why: the author's "the plugin should be composable".
- **Parametrized** {#parametrized}: a number or a choice the code acts on (a timeout, a limit, a threshold, a width, a
  delay, a size budget, a default preset) is a named configuration item with its default, never a literal in the
  code: plugin-wide in the spec's configuration (or the viewer spec's for the UI's), and per call where a caller may
  need its own (an options argument). Each is a row of its design's Configuration table and of its package's
  `_spec` Configuration table. Why: the author, 2026-11-24: "in general, things should be parametrized."
- **Command-driven** (§command-reachable): everything the UI does is a command of the plugin; no agent tools in this
  version (the author: "no agentic assistant support").
- **Excluded test suites** (the author, 2026-11-25): every run skips the particle tests (tens of GB) and Prism's
  (being removed): `--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`.
- **testing**: the tiers are the repository's three lanes (quick, medium, heavy; root `AGENTS.md`); the shared
  harness's guards (allocation, heap, timing in `itWithin`) for the hot paths each design names. A gesture or a DOM
  part is tested through its story's composition with the browser's event order (as Seq\*'s manifest has it);
  a test on a fake clock waits on the plugin's settle, never a fixed step.
- **ui**: the runtime and design system are `@molstar/core/reactive` and `@molstar/ui` (no rxjs; React only as an
  optional adapter); `ReactiveModel`, `State` and `derive` replace the reactive-models pattern.
- **representations**: the session is one tree on `@molstar/core/repr` (JSON by default or MessagePack, S-expression
  printing for inspection); v5 session files are translated on open, never written.
- **Followups** (§followups) go to `packages/struct/TODO.md` once it exists; until then to the open work folder's
  `state.md`.
- **Headers**: the Mol\* header with the year and `@author` lines; otherwise the root `AGENTS.md` rule.
- **Lane models** (§model-per-task): Sonnet as the fast model for scoped lanes (fixes, mocks, splits, fast reviews);
  the strong model for design-heavy lanes and strong reviews.
- **Features are invariant**: the features list and the edge-case catalog say what the viewer does, never which viewer
  did it before. Why: the author, 2026-11-24.
- **Mocks** (§interactive-mocks): in the Storybook under `Struct*/Viewer/Design/Mocks/`, design pages under
  `Struct*/Viewer/Design/`; no package imports a mock, and the merge that lands the built view deletes it.
- **The Storybook's Design pages follow the designs** (as in Seq\*): a design change a reader of the package needs is
  folded into its page under `Struct*/Viewer/Design` in the same change; the pages never cite `.scaffolds/struct/`.
- **A fold-back at every close** (tightens §reconcile-before-merge): every close writes `foldback.md` with the author's
  decision on its own line.
- **The novice pass is standing** (tightens §used-before-done's "may"): every slice that draws.
- **Configurable when in doubt** (with §parametrized): where a design picks one of several reasonable options, the pick
  is the default of a configuration item and the others its values; a decision of shape stays one way. Why: the author
  at Gate 0, 2026-11-25: "when in doubt, generally go with "configurable" route."
- **Patterns before view mocks** (tightens §interactive-mocks): the shared component patterns come first, each page
  proving its rules by a measured checklist and the alignment sweep; a view mock composes them and is reviewed against
  them by measurement, never by eye alone. Why: the mocks composed lane by lane kept failing the author's look until
  the patterns existed (foundations' fold-back, B1).
- **A remark on a mock is a rule**: the author's correction on a mock is written into the visual language or the UX
  principles in the same change, and into the sweep or the checklist when it can be measured. Why: the same looks
  recurred until written down (B3).
- **Lanes never stage** on the shared checkout: the orchestrator commits the paths a lane reports, never a whole tree.
  Why: one lane's lines landed in another change's commit (B5).
- **A typed API has negative probes** (with the code mocks): every typed path of the public API has a `@ts-expect-error`
  probe in the code mocks, and from slice-1 in `@molstar/struct-plugin`'s tests; an API lane keeps a strong review.
  Why: NAMES round 2's mocks compiled while the typed `run` was never picked (slice-0's fold-back, B3).
- **A look bug is a shared pattern's** (with §single-design-system): a layout or chrome bug is fixed once in
  `@molstar/ui`'s pattern and every view takes it; a brief names the pattern, not the view. Why: the author, twice in
  a day: "a common pattern in the packages/ui and applied consistently" (slice-2's fold-back, B5).
- **A known regression blocks its path** (with the author's "perf and allocations gate merges"): an open allocation or
  time regression is fixed before a lane on its path merges, and the path's bench runs at that merge. Why: a hover
  regression open since slice-2 outlived slice-3's merges on its path (slice-3's fold-back, B3).
- **A colour is checked against the screen** (with §parametrized): a new colour keeps clear of the palettes shown
  beside it (the data's themes, legends, highlight, select) and is a setting. Why: the PAE box's tones were pLDDT's own
  yellow and orange (slice-3's fold-back, B5).
- **A rebuilt view keeps the old one's details**: a view replacing a v5 control keeps every parameter, option, default
  and example reachable, and a more capable sibling (Prism's) is the bar where one exists. Why: "we should not lose
  'fidelity' of the details that already worked well in V5" (B6).
- **Headroom before a raise**: sizes grow (trim, then raise), and a raise names its bytes, cause and the trim tried;
  under about 1 % headroom the next lane that grows the bound trims first; an extension's start delta is 0 B (lazy).
  Why: the app's start bound rose five times in a day (B13).

## Open items

`packages/struct/TODO.md` once it exists (§followups).
