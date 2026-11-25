# Storybook: one Struct\* group, design before components before the viewer

## Intent

The Storybook is where the viewer is designed, looked at and checked before and while it is built: the design pages
a reader of the packages needs, the mocks played at a design gate, the viewer's parts in every state, the real
compositions, and each extension. The author: "The storybook should be organised better too in general", and "Struct
› Viewer › Design ... with mocks being another subfolder? because there will be "non ui" design components too".

## Precedents

- Seq\*'s storybook package (`packages/seq/storybook`): taken, one private package holding the module's stories and
  pages; design pages that follow the agreed designs and never cite the scaffold; features apart from examples; one
  story per view with a headless twin; fixtures served by a Vite plugin, read from disk in Node. Departs: Struct\*'s
  mocks sit under Design (the author's ask), and extension stories have their own branch.
- `@molstar/ui`'s `UI` group: taken, foundations and components in isolation with a theme decorator, its preview module.

## Decision

### The package

- `@molstar/struct-storybook`, `packages/struct/storybook`, private; registered in `storybook/packages.ts` with group
  `Struct*`, its Vite plugin serving the fixtures, and a preview module that loads `@molstar/ui`'s foundations
  stylesheet and theme decorator (as the `UI` group's). Its stories live in `src/_stories/`, its twins in `_test/`.
- It depends on `@molstar/struct-plugin`, `@molstar/struct-viewer`, and (as devDependencies) the extensions it shows;
  until those packages exist the mocks run on `@molstar/core` and `@molstar/ui` with stand-in models
  (`support/fake-plugin.ts`). Nothing imports it.
- Extensions' stories live here, not in the extension packages: an extension package then needs no Storybook
  dependency, and every extension story uses the same fixtures and decorator.

### The tree

```
Struct*/
  Introduction                         what Struct* is, how to read this group (MDX)
  Viewer/
    Design/                            the design pages (MDX), in reading order:
      UX principles, Visual language (with its Examples)       built
      Overview, Features, Edge cases, Packages, Plugin context, Commands, Composition,
      Session, Formats, Views, Extensions, Storybook            each with its promoted design
      Patterns/                        the component patterns every mock is built from, each proving
                                       the rules it lists (README: the review checklist):
        Panel, Inspector, Rows, Media rows, Sections, States, Command menu, Popover
      Mocks/                           the UI mocks played at the design gate, one folder per view:
        Shell, Scene (with its inspector), Selection, Commands, Export, StagePane, State tree,
        Home (and drop), Presets, Snapshots (and the Story card), Settings (and the canvas look),
        History (and the Log), Help, Sequence (and the trajectory), Volume, Particles
    Components/                        the viewer's parts in isolation, over stand-in models:
      <Part>/Default, Empty, Crowded, Long names, Busy, Error, Narrow, Dark
    Features/                          how something works, on whichever data shows it best:
      Selection, Focus, Measurements, Superposition, Clipping, Trajectories, Volumes,
      Sequence link, Snapshots and stories, Sessions, v5 sessions, MolViewSpec, Undo, Export image, …
    Viewer/                            the real compositions:
      Default, Minimal, Custom UI, Embedded, Two viewers, Headless image
    Examples/                          datasets as a reader would open them: 1CBS, 4HHB, an EMDB map,
                                       an AlphaFold model, an MVS story, a trajectory, …
  Extensions/
    <Name>/Mock                        the extension's mock (until its views land): Model Archive,
                                       Command language; the others' with their slice
    <Name>/<Story>                     its views in the real viewer, and its parts in isolation
```

- **Design** holds pages and mocks. A page mirrors an agreed design (its decisions, tables and pictures a reader of
  the packages needs) and is updated in the change that changes the design; it never cites the scaffold. The pages
  with no UI (Packages, Plugin context, Commands, Session) carry the code mocks as highlighted, type-checked code
  (the code imported from `src/_stories/design/code/*.ts`, compiled with the package).
- **Patterns before mocks**: a pattern page shows one shared UI pattern from `@molstar/ui` only, in light and dark, at
  the docked width (280) and the narrowest (180); a mock composes patterns and never sets its own padding, gap or type,
  and is reviewed against the patterns' checklist. A look no pattern has is a gap in `@molstar/ui`, not a local style.
- **Mocks are a reference, not the source of truth** (the author, 2026-11-24): they show a flow so it can be felt; the
  designs decide behavior and `@molstar/ui` the look, and where a mock differs, the mock is wrong (a note, never a
  decision). Every mock sits in a `Docked` place on the right (`support/docked.tsx`), as the shell docks its panels, so
  it is nested as the built view will be. A mock is one folder however long (never split for size). Mocks are crude on purpose: fake data, stand-in models with the same shapes as the plugin's models (from the
  code mocks), no performance work. No package imports a mock; the change that lands a built view deletes its mock and
  moves its story into Components or Viewer. A mock has a smoke twin (it mounts, it has no console error), nothing
  more.
- **Components** show each part of `@molstar/struct-viewer` over stand-in models, in its states: default, empty,
  crowded (hundreds of rows), long names, busy, error, at phone width, in dark. A part's states are the edge cases its
  design names (EC ids in each story's description).
- **Features** explain how something works (as Seq\*'s Features): a short MDX header, the live viewer, a twin that
  checks the outcome.
- **Viewer** holds the compositions the composition design names: the default (what the app is), the minimal plugin
  with no optional part, a custom UI (a few host views over the plugin's models, no default view), embedded, two
  viewers on one page, a headless image render.
- **Examples** are datasets, one story a view of it.

### Headless twins

- Every Components, Features and Viewer story exports its composition as a function (`compose(ctx)`), used by the
  story and by its twin in `_test`: the twin runs the composition headless (jsdom for the views, a fake clock that
  waits on the plugin's settle), drives the gestures the story shows in the browser's event order, and checks the
  outcome (the models' state, the commands run, the undo steps). Examples get a twin that loads and renders an image
  headless when the GL backend is there (the medium lane), skipped otherwise.
- Twins are quick-lane tests unless their fixture is large (then medium), per the repository's lanes.
- **Plugins in stories and twins**: a twin creates its plugin with `testStructPlugin()` (composition.md, Tests share
  one composition: headless, fixtures only, Node-safe ports), **one plugin per test file** in the quick lane, reset
  between tests; a story creates its plugin with `domPorts()` (the viewer's DOM ports) and the same composition, so
  story and twin differ only in their ports.

### Fixtures

- Small fixtures are committed in `packages/struct/storybook/fixtures/` (a few small structures, a small map, a short
  trajectory, an MVS story, a SeqViewSpec, a v5 session of each shape, a session of each form). The Vite plugin
  serves the folder at `/fixtures/`; in Node the twins read it from disk through the plugin's assets port. Generated
  data (a scene with 2,000 components, 3,000 segments) is made in code from a seed.
- **Network**: tests never reach the network. Stories default to fixtures; a few stories that show a database load
  (load by PDB id, PAE fetch, Zenodo) are marked `Online` in their name and tag, have no twin that fetches (their twin
  stubs the fetch), and are excluded from the Storybook smoke run.

### Sidebar order

- The global order puts the libraries first, then the modules: `UI`, `Struct*`, `Seq*`, then the rest; existing
  groups unrelated to Struct\* are left as they are.
- Inside `Struct*`: Introduction, Viewer (Design, Components, Features, Viewer, Examples), Extensions (alphabetical).
  Inside Design: the pages in reading order, then Patterns, then Mocks.
- The order is one entry in `storybook/.storybook/preview.ts`'s `storySort`, added with the package.

## Defaults

- A Components story opens at its default state with the theme toolbar's current theme; the states are sibling stories,
  not controls, so each has its own URL and twin.
- A mock story has the "Reference mock" banner across its top (`support/mock-frame.tsx`, `ReferenceBanner`): it shows
  the flow; the designs and `@molstar/ui` decide. Its notes (`check:`, `gap:`, `question:`) sit under it.

**Mock**: none (this design is about where mocks go). **Precedent**: Seq\*'s storybook.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `Struct*` (the sidebar group's name) | `Struct*` from the start | the module's name; nothing it replaces shares it | `Struct* (next)` while it replaces another |
| online stories | marked `Online` (name and tag), out of the smoke run, their twins stub the fetch | no flakes from the network | none at all |
| extensions' stories | in the storybook package | one fixture set, no Storybook dependency in extensions | in each extension |
| the global sidebar order | `UI`, `Struct*`, `Seq*`, then the rest | the libraries, then the modules | any (one `storySort` entry) |

## Rejected alternatives

- **Mocks in a prototypes package**: rejected (the author: mocks under Design).
- **Stories in each package** (`@molstar/struct-viewer`'s `_stories`): rejected for the viewer and the extensions;
  the stories need fixtures, extensions and compositions that a library package should not depend on. `@molstar/ui`
  keeps its own stories, as now.
- **States as Storybook controls**: rejected; a state as a story has a URL, a twin and a place in a review.

## Consequences

- The package joins the inventory, the workspace and the root tsconfig references; `storybook/packages.ts` and
  `preview.ts`'s order gain one entry each.
- Every mock follows [visual-language.md](visual-language.md) and is played against its Visual checks and the patterns'
  checklist; the mock lanes' rules are in the work folder's `briefs/mocks-rules.md`.
- Every design that draws something names its mock under `Struct*/Viewer/Design/Mocks/` or
  `Struct*/Extensions/<Name>/Mock`; every built part lands with its Components stories and twins.
- `pnpm deploy:local` publishes the group with the rest of the Storybook.

## Tensions

- **Design pages vs. designs**: the pages copy what a reader needs, so they can drift from the designs. Settled as in
  Seq\*: the change that changes a design updates its page; the gate's review reads both.
- **Twins in jsdom vs. the browser**: a twin proves the models and the commands, not the pixels. The visual smoke
  tests and the novice pass cover the rest.

## Self-check

- Claim: mocks compose the patterns and never style themselves. Negated: a mock needs a look no pattern has. That
  world is a gap in `@molstar/ui`, added there and shown as a pattern.
- Claim: mocks live under Design and die when their view lands. Negated: a mock outlives its view. That world shows
  two versions of a view; the landing change deletes the mock by rule.
- Claim: stories need no network. Negated: a story depends on a live server. That world flakes; online stories are
  marked and stubbed in their twins.

## In the specs

| Decision | Where |
|---|---|
| The package, its registration and order | design-only: the Storybook's organization, documented in the package's README |
| The tree and what goes where | design-only: the Storybook's organization |
| Twins as quick or medium tests | design-only: the package's tests follow the repository's lanes |
| Fixtures and the network rule | design-only: the package's README |

