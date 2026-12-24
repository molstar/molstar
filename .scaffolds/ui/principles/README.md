# ui: the principles here

`@molstar/ui` (`packages/ui/core`) is Mol\*'s shared UI runtime and shell, composed by every v6 app. `.scaffolds/ui/` is its
instance of the principles package, and this README is the manifest the `principles-router` skill reads. It governs
`packages/ui/core/` (its code, `_spec/` folders, stories and tests) and `.scaffolds/ui/`; the rest of the repository follows
its root `AGENTS.md`, which wins where both speak about the same thing. The changes it makes to the apps that
compose `@molstar/ui` (Struct\*'s viewer moving onto a shared part) follow those apps' own scaffolds and specs.

**`.scaffolds/ui/` is a development scaffold**, kept, and never cited by code ([../../AGENTS.md](../../AGENTS.md)).

## Provenance

The package is `.scaffolds/principles/`, shared with the other scaffolds, as it stands on 2026-12-05 (`master` at
`93c36e30c`). An update is a re-sync of the shared package, never a fork here.

## Folder map

| The package says | Here |
|---|---|
| `.principles/` | `.scaffolds/principles/` |
| `.design/`, `.sources/`, `.records/` | `.scaffolds/ui/design/`, `.scaffolds/ui/sources/`, `.scaffolds/ui/records/` |
| `.execution/`, `.tmp/` | `.scaffolds/ui/execution/` (committed and kept, never cited from outside), `.scaffolds/ui/tmp/` (gitignored) |
| `_spec/` | `packages/ui/core/src/<area>/_spec/README.md` and `packages/ui/core/src/components/<part>/_spec/README.md` |
| skills linked from `.agents/skills/` | not linked: the skill files are read directly ([../AGENTS.md](../AGENTS.md)) |
| the checks: id, path, merge | `node .scaffolds/principles/_checks/<check>.ts --package .scaffolds/principles --instance .scaffolds/ui` ([../AGENTS.md](../AGENTS.md), Checks) |

## Modules

The router picks from the "Read before" column.

### From the package

| Module | Kind | Read before | Covers |
|---|---|---|---|
| [_core](../../principles/_core/README.md) | rule set | any non-trivial work (the `principles` skill loads it) | how the principles work and how work is run |
| [architecture](../../principles/architecture/README.md) | rule set | the package's public API, ports between the shell and an app, commands, performance | ports, API surfaces, composition root, commands, performance |
| [ui](../../principles/ui/README.md) | rule set | every part of the package: models, views, components, stories | frontend state and logic, design system and Storybook, views as representations, the interaction matrix |
| [testing](../../principles/testing/README.md) | rule set | tests, guards, stories as tests | test tiers (here the repository's lanes) |

### The project's own

None.

## Adaptations

What is `@molstar/ui`'s and in force now. The package's rules hold as written except where a line here says how it
applies them.

- **representations**, **queries**: not read by default; the package holds no document and no query language. A
  design that touches either reads it.
- **architecture**: `@molstar/ui` plays `lib/` (a library layer under every app); an app is the composition root. The
  root package rules win where they differ.
- **Invariant from the app layer** {#app-invariant}: what enters the package is a general mechanism; an app's
  concepts, defaults, words and modes stay in the app, and an API that only one app can use is not added. A finding
  from one app enters as the generic mechanism behind it, named so a third app with a different domain reads it right.
  Why: the authors, 2026-12-05: every app composes the same shell, and a word of one app's domain in it is a word every
  other app must work around.
- **On its own terms** {#own-terms}: the designs, specs, stories and tests say what the package is and does; an idea's
  origin is said in words in the sources table only, never as another project's path, file, design name or quote.
  Why: the authors, 2026-12-05: the work is independent of the projects it reads.
- **One shell, every app** (tightens §single-design-system): a shell or stage behaviour two apps build for themselves
  moves into the package with a generic name, and both compose it; what is one app's alone stays there. Why: two
  apps' copies of one mechanism drift apart in look and keys.
- **A look correction is as narrow as it was asked** {#narrow-look-fix}: a change the authors ask for some elements
  (titles, tabs) gets a token of their own, and a shared token changes only with all its uses listed and agreed. Why:
  a weight lowered for titles and tabs lightened every section header and action (slice-1 to slice-2).
- **An app keeps its behaviour** {#app-behaviour-kept}: a shared part an app moves onto, or a shared part's change,
  keeps every app's behaviour as it was, recorded in the app's test on the real part before the change; a difference
  is the authors' word, asked, never a lane's. Why: a plan picked a band's mode the app had never had (slice-2), and a
  field's Escape reached an app's search behind a test on a stand-in input (slice-3).
- **A removal says where the focus goes** {#focus-after-removal}: a part that removes the focused element gives the
  focus to a named place, never the page, and its test reads `activeElement` (dom § 7). Why: six parts dropped the
  focus to the page in slice-3, each found by use.
- **A name holds its visible words** {#name-holds-words}: a control that shows words is named with them (a caption,
  a value, a speed), checked by the package's axe helper. Why: three parts built by three lanes named controls without
  their visible words, each past its review (slice-4).
- **One grammar, every list** {#one-list-grammar}: the selection grammar's keys and pointer rules are one test table
  run against every list part; a list opting out of a row names it. Why: a list shipped without Shift+arrows, and two
  others lack it too (slice-4).
- **A budget is never met by deferring the first interaction** {#budget-not-deferral}: past a size budget, only rare
  paths load on first use; a name, the focus's place or a key's action never does, and the budget is asked. Why: a
  trim made names and a fold's focus arrive a tick late (slice-4).
- **A check proves it can see, where it runs** {#check-sees}: every check helper the tests share (axe, the
  allocation guard, the sheets' parse) has a canary, a test that plants what the check must report inside the real
  composition it guards (the shell's root, an app's viewer) and fails when the check reports nothing; a change to the
  test environment (the setup, the sheets, a stub) runs the canaries. Why: two green merges together left axe reading
  no words inside the shell's root, matching nothing in seven of an app's runs, green (slice-5).
- **Composers stay green**: every step keeps Struct\*'s and Seq\*'s viewers, their stories and their apps passing
  (`pnpm test:unit packages/ui/core packages/struct packages/seq`, their builds). Why: the package is under every app; a
  change that only its own tests see is not done.
- **New in v6, never released** {#unreleased-api}: `@molstar/ui`, Struct\* and Seq\* have no released API, so a
  change to them is no break and no backwards compatibility is kept: nothing goes into the migration notes (`.changelogs/`), no shim or deprecated alias is kept, and the
  composers (Struct\*, Seq\*) are moved in the same change. An API change is still a design decision, agreed in its
  design. Why: the authors, 2026-12-05: "the ui and struct is new to v6 .. so we are not breaking anything .. it waas
  never released"; and of Seq\*: "that's also new. so there is no backwards compat to maintain for this".
- **Every new behaviour has a story and a jsdom test** (with §stories-are-tests): a story in `packages/ui/core`'s
  `_stories`, and a jsdom test driving the gesture with the browser's event order.
- **Mocks** (§interactive-mocks): a design's mock is a story under `Design/Mocks/` in `packages/ui/core`'s Storybook
  section, built on the package's public parts where they already do the job; no module imports it, and the merge
  that lands the built behaviour deletes it.
- **testing**: the tiers are the repository's three lanes (quick, medium, heavy; root `AGENTS.md`); the shared
  harness's guards for the hot paths a design names (a drag's frame, a hover, a list's scroll).
- **ui**: the runtime is the package itself (`@molstar/ui/dom` on `@molstar/core/reactive`); React only as the
  optional adapter (`react/`).
- **Followups** (§followups) go to the open work folder's `state.md`, then to a `packages/ui/core/TODO.md` once the first
  slice closes.
- **Headers**: the Mol\* header with the year and `@author` lines; otherwise the root `AGENTS.md` rule.
- **Lane models** (§model-per-task): the fast model for scoped lanes (a component fix, a story, a spec fold); the
  strong model for the shell's redesign and its reviews.
- **A fold-back at every close** (tightens §reconcile-before-merge): every close writes `foldback.md` with the authors'
  decision on its own line.
- **A remark on a mock is a rule**: the authors' correction on a mock is written into its draft or design in the same
  change, and into the mock's twin when it can be tested. Why: the docking mock's first play (gate 0b, 2026-12-05)
  found five behaviours the draft had left loose.
- **The novice pass is standing** (tightens §used-before-done's "may"): every slice that draws.

## Open items

The open work folder's `state.md` (§followups).
