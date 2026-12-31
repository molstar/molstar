# Mol\*

Mol\* is a library and set of apps for viewing and analyzing molecular structures and volumes. This branch line is
**v6**: a pnpm workspace of ESM packages, explicit plugin composition, per-app builds, and a new viewer (Struct\*): a
headless plugin and its default UI. Start with the [v6 docs](apps/docs/src/content/docs/v6/index.md), the
[contributing guide](apps/docs/src/content/docs/v6/contributing/workspace.md) and the
[checklist](.scaffolds/workspace/plans/checklist.md) (what is done and what is not).

## Where things are

| Path                                            | What                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                 |
| ----------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `packages/{core,io,model,graphics}`             | library layers, imports one way: `engine → graphics → model → io → core`; state [_spec](packages/core/src/state/_spec/README.md), model [_spec](packages/model/_spec/README.md), io [_spec](packages/io/_spec/README.md)                                                                                                                                                                                                                                                                                             |
| `packages/engine/{core,headless}`               | the plugin engine (`PluginContext`, the state tree, transforms; Struct\* and the classic UI run on it), Node capture                                                                                                                                                                                                                                                                                                                                                                                                 |
| `packages/struct/mvs/{builder,runtime,stories}` | MolViewSpec: standalone builder, Mol\* runtime, a story in a page (`<mvs-story>`, [_spec](packages/struct/mvs/stories/_spec/README.md))                                                                                                                                                                                                                                                                                                                                                                              |
| `packages/struct/query-language`                | `@molstar/struct-query-language`: MolQL, MolScript and the PyMOL, VMD and Jmol transpilers; a library below `model` (depends only on `core`), in Struct\*'s folder                                                                                                                                                                                                                                                                                                                                                   |
| `packages/ui/{core,v5}`                         | `core` (`@molstar/ui`), the shared UI of Struct\* and Seq\*: a JSX DOM runtime on core's reactive states (`@molstar/ui/dom`, [_spec](packages/ui/core/src/dom/_spec/README.md)), the shell, the stage, commands and components ([AGENTS.md](packages/ui/core/AGENTS.md)); `v5` (`@molstar/plugin-ui-v5`), the classic React UI                                                                                                                                                                                       |
| `packages/seq/*`                                | Seq\*, the sequence viewer ([AGENTS.md](packages/seq/AGENTS.md))                                                                                                                                                                                                                                                                                                                                                                                                                                                     |
| `packages/extensions/`, `apps/`, `examples/`    | each owns its dependencies and build                                                                                                                                                                                                                                                                                                                                                                                                                                                                                 |
| `servers/`, `cli/`, `distributions/`            | servers, command-line packages, the `molstar` distribution                                                                                                                                                                                                                                                                                                                                                                                                                                                           |
| `smoke/`                                        | packed-consumer and browser checks                                                                                                                                                                                                                                                                                                                                                                                                                                                                                   |
| `apps/docs`                                     | the documentation site (Astro Starlight): the v5 and v6 docs in `src/content/docs/`                                                                                                                                                                                                                                                                                                                                                                                                                                  |
| `storybook/`                                    | Storybook for the packages registered in `storybook/packages.ts` (stories in `_stories/` folders)                                                                                                                                                                                                                                                                                                                                                                                                                    |
| `.changelogs/`                                  | the change log: an entry file per branch (`unreleased/`), the release notes, the v6 changes and migration notes ([AGENTS.md](.changelogs/AGENTS.md))                                                                                                                                                                                                                                                                                                                                                                 |
| `packages/struct/*`                             | Struct\*, the structure module: the headless plugin, its default UI and the app (`apps/struct-viewer`) ([AGENTS.md](packages/struct/AGENTS.md))                                                                                                                                                                                                                                                                                                                                                                      |
| `.scaffolds/`                                   | development scaffolds: a principles package, a folder each (`workspace/`: the v6-wide plans, designs and the work checklist, `core/`: core's, `graphics/`: `@molstar/graphics`' (partial), `io/`: `@molstar/io`'s (partial), `model/`: `@molstar/model`'s (partial), `engine/`: `@molstar/engine`'s and `@molstar/plugin-ui-v5`'s (partial), `seq/`: Seq\*'s, `struct/`: Struct\*'s, `ui/`: `@molstar/ui`'s designs, sources, work, records); agent context, never cited by code ([AGENTS.md](.scaffolds/AGENTS.md)) |
| `scripts/workspace/`                            | the package inventory (`inventory.json`) and the workspace checks                                                                                                                                                                                                                                                                                                                                                                                                                                                    |
| `test-harness/`                                 | the allocation, heap, scaling and timing guards the packages' opt-in tiers share (`@molstar/test-harness/*`, a dev dependency)                                                                                                                                                                                                                                                                                                                                                                                       |

## Commands

Node 22.13+ and the pnpm version in `package.json`; `mise install` sets up both (`mise.toml`, which also wraps the
scripts below as tasks: `mise tasks`).

```sh
pnpm install
pnpm build                 # libraries, apps, distribution
pnpm dev:apps -- viewer    # one app in watch mode
pnpm lint                  # Biome
pnpm format                # Biome (code, JSON) and Prettier (Markdown, YAML, SCSS); format:check in CI
pnpm test:unit             # the quick test lane (Vitest, ESM; one run for every package, `vitest.config.ts`)
pnpm test:unit packages/ui/core # a folder or file filter; `pnpm test:watch` for watch mode
pnpm test                  # lint and the quick lane
pnpm test:medium           # the medium lane; `pnpm test:native -- medium` with the native GL backend
pnpm test:heavy            # the heavy lane (after `npx tsc -b`: its CLIs run built)
pnpm check:workspace       # package boundaries, exports, imports, the inventory
pnpm clean:stale           # what `lib` folders still have of sources that are gone (after a pull or a rename)
pnpm version:check         # the release rules: versions, ranges, peers, what a published package carries
pnpm graph                 # the package graph by layer (--all, --mermaid, --dependents <name>, --why <a> <b>)
pnpm deploy:local          # build, then the GitHub Pages folder in deploy/data (apps, struct-viewer/beta/, ui-storybook/)
npx tsc -b                 # every project, by references
```

## Rules for every change

- **Packages own their dependencies.** Import only what a package's `package.json` declares, through its exports; never
  reach into another package's `src` by path. A new package goes into `scripts/workspace/inventory.json`, the root
  `tsconfig.json` references; `pnpm check:workspace` checks them. Tests need no mapping: Vitest resolves workspace
  packages to their sources through the `molstar-src` export condition.
- **Folders by area.** An area gets a folder once it has more than one package: `packages/<area>/<package>`, with `core`
  for its base package (`engine/{core,headless}`, `ui/{core,v5}`, `struct/*`, `seq/*`). The layers (`core`, `io`,
  `model`, `graphics`) stay flat until one grows a second package. A folder is not API: moving one renames no package,
  so a folder can move in any release; a package name is published, so it is settled before the first publish.
- **Packages release together, by role** (`scripts/workspace/release-rules.mjs`; `pnpm version:check` checks them,
  `pnpm graph` shows the graph, `--why <a> <b>` a path in it). A package's `kind` in the inventory gives its role:
  `library` (a layer or module others build on), `extension` (plugs into an app's plugin), a leaf (`app`,
  `distribution`, `cli`, `server`), or internal (never published). Every public package has `version.json`'s version.
  Internal ranges are `workspace:^`. An extension takes the libraries it uses as `peerDependencies`, each also a
  `devDependency`, and whoever depends on a package with peers declares them too. A public package depends on no private
  one at run time; its external ranges are carets (the `catalog:` in `pnpm-workspace.yaml`), not exact versions. No
  dependency cycle, one closed by a `devDependency` included: a test that needs a package above its own goes into that
  package (or is named in `release-rules.mjs`'s `DevCycles`, with why). A new public package also gets
  `repository.directory`, `engines.node`, `publishConfig`, a README and a LICENSE: copy them from a package of its role.
- **Reuse before writing helpers.** Before inlining a generic routine (hashing, sorting, array and typed-array helpers,
  sets, maps, memoization, vector and matrix math), look in `@molstar/core`: `util/`, `data/util/` (hash functions,
  sort, array, grouping), `data/int/` (`OrderedSet`, `SortedArray`, `Interval`), `math/` (`linear-algebra/`,
  `geometry/`) and `algorithms/` (`sequence/`: alignment). If nothing fits and the code is generic, suggest adding it
  there with a test instead of keeping a private copy; ask before changing a public API. Inlining in a hot loop on
  purpose is fine: say why in a comment.
- **ESM with NodeNext**: relative imports end in `.js`. Source is resolved through the `molstar-src` export condition in
  development and tests.
- **Formatting and lint** are the repository's (`biome.json`, `.prettierrc.json`): run `pnpm format` and `pnpm lint`
  before committing. Biome's per-package `noRestrictedImports` rules are architecture, not style: do not loosen them to
  make an import pass.
- **Headers**: every source file starts with the Mol\* copyright header and its authors. Every file a change modifies
  gets its header updated in the same change: an `@author` line for the change's author (the git user, e.g.
  `@author David Sehnal <david.sehnal@gmail.com>`), added after the existing ones unless it is already there, and the
  copyright year range extended to the current year (`2019` → `2019-2026`, `2019-2024` → `2019-2026`).
- **Tests** are in one of three lanes ([Tests](#tests-three-lanes)) and live in `_test/` folders next to the code, run
  by Vitest (`import { describe, expect, it, vi } from 'vitest'`, no globals; DOM tests opt in with
  `// @vitest-environment jsdom`); they never reach the network. A new `_test/` folder in a published package needs
  `"./<dir>/_test/*": null` in its `package.json` exports, or its `./*` wildcard publishes the tests and
  `check:workspace` fails in CI; `pnpm lint` checks it from the sources (`scripts/workspace/test-exports.mjs`, `--fix`
  adds the entries).
- **Pull requests** use [the template](.github/pull_request_template.md): a short description, then its Actions
  checklist, each box ticked only when done (say why one does not apply). Keep the description concise: a bullet per
  change (what it does, its API, its spec section), whether anything breaks, the stories to look at; no history, no test
  counts, no list of checks run. The detail is in the specs and the commits.
- **User-facing changes** get an entry file of the branch's own in `.changelogs/unreleased/` (see
  [its AGENTS.md](.changelogs/AGENTS.md)); a branch never edits the root `CHANGELOG.md`, which a release writes. A break
  of a published API is marked `[Breaking]` and carries its migration note in the same entry; a fix that also applies to
  5.x is marked `[5.x]`.
- **Keep the docs true**: a change that moves what a package's `_spec/` (or a scaffold's design or plan) says updates it
  in the same commit; code comments cite the spec section they follow (`harness.md §6`, `api.md §2`). Specs are for
  agents: terse, a rule and its reason, no history; open items go to the package's TODO.
- **Keep the published agent guides true**: what a published package tells an agent building **with** Mol\* (its
  README's first screen, its `skills/` pages, the examples they quote, the generated reference; not this file, which is
  for work **on** Mol\*) changes in the same commit as the public API, command, part, default or error it speaks of. New
  public functionality is added to the map of needs ("you need this, use that"), or the pull request says why not. A
  guide's code is an example's own source, never a copy typed by hand; a pitfall is first made an error or a better
  default, and only then written down. Why: an agent trusts the page that ships with the installed version, so a stale
  one is worse than none. (The `skills/` pages and the reference are planned: until they land, this is the READMEs and
  examples.)
- **Question the specs**: a spec records decisions, some made in passing by agents. Working in a package, re-read its
  foundational choices and raise any that the code, measurements or the maintainers' intent contradict, or that have no
  reason recorded; ask, don't silently follow or rewrite.

## Tests: three lanes

A test's lane is its Vitest tag; the root `vitest.config.ts` picks a lane by `--mode` and imports only the files that
can hold its tests.

| Lane                                                     | What goes there                                                                                                                                                                                                    | Command            | CI                                                                              |
| -------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ | ------------------ | ------------------------------------------------------------------------------- |
| quick (untagged)                                         | deterministic, no clock, small fixtures: well under a second a test on CI, seconds a package                                                                                                                       | `pnpm test:unit`   | every push, in 4 shards (`Quick tests`)                                         |
| medium (`{ tags: ['medium'] }`, `// @module-tag medium`) | a second or more a test, deterministic: large fixtures (1cbs over two cells, the exosome animation), the rest of a sweep (axe over every tab, every shader, every layer), a whole app session, the native GL suite | `pnpm test:medium` | every push, in 4 shards (`Medium tests (native GL, n/4)`, with `gl` under Xvfb) |
| heavy (`{ tags: ['heavy'] }`, `// @module-tag heavy`)    | wall-clock bounds and ratios, scaling by size, full-size fuzz and oracles, a million rows, CLIs in a process (built first), Chrome                                                                                 | `pnpm test:heavy`  | nightly, by hand, and on a PR labelled `heavy tests` (`tests-heavy.yml`)        |

- **A test slow by nature moves, and keeps a quick representative**: one layer of a sweep, the smaller fixtures, a short
  fuzz, a smaller scale. A wall-clock bound goes in `itWithin` (`test-harness/src/timing.ts`): the test runs quick
  without the bound and heavy with it, the best of three runs (`tries: 1` for a test about one run's time). Coverage is
  never dropped: medium runs on every PR. Why: the PR checks finish in minutes, and the edit loop in seconds.
- **A test slow by waste is fixed, not moved**: a fixture computed once per file, not per `describe`; fake timers where
  real ones only wait; no rebuild per test.
- **A test waits for the thing, not for a time**: `whenLevelsMade` or `drawSettledView` for a view's levels,
  `identifyRead` for a pick, `until` for a condition (it fails where the condition never holds). Where time is the
  subject (levels let go, a view at rest, buffers released idle) it passes as the test says: Vitest's fake timers, with
  Dawn `stepClock` (`engine/headless`'s `_test/step-clock.ts`). Why: a sleep long enough on a laptop is too short on CI,
  where the test then fails, or checks less and passes.
- **Tag in the test's own file**, inline or by `@module-tag` on a line of its own: the config reads the files to decide
  what a lane imports (a filtered-out file is still imported, and imports are about half the run). Helpers that tag are
  heavy only (`itWithin`, Seq\*'s smoke stories): the heavy lane imports every file. A test file imported by another
  runs its medium tests in its own file only. Tags inherit (a heavy test in a medium `describe` is heavy), and the lanes
  are exclusive. A medium test may build on the state an earlier medium test left, never on a quick one's.
- `--mode pr` runs quick and medium (what a PR checks; `pnpm test:native` runs it with the GL backend), `--mode all`
  every lane; `pnpm check:publish` runs quick and medium (the GL suite skips without `gl`). Run the quick lane in the
  edit loop, the medium lane when you touch what it covers, the heavy lane when you touch what it bounds and at
  checkpoints.
- **WebGPU in CI**: the headless WebGPU tests (skipped without Dawn) run on every push in jobs of their own
  (`WebGPU tests (Dawn, n/4)`, a software Vulkan, in 4 shards: `--mode webgpu`, the quick and medium lanes of the files
  that can reach Dawn; required: they fail instead of skipping, `MOLSTAR_REQUIRE_WEBGPU`, which the mode sets), their
  heavy tests with the heavy lane (`--mode webgpu-heavy`, a job of its own in `tests-heavy.yml`). A file can reach Dawn
  only through `@molstar/engine-headless`'s `_test/webgpu-module.ts` or `webgpu-plugin.ts` (from another package
  `/testing/webgpu-*`, exported in the workspace alone: a WebGPU test that needs an extension above the engine goes in
  `tests/src/webgpu`), or by loading `webgpu` by name (`import('webgpu')`, `require.resolve('webgpu')`): the config
  finds the mode's files by that, so a test that gets a device another way is skipped in every job. Locally:
  `pnpm test:native -- webgpu`, and as CI has it, without a GPU, `pnpm test:native -- webgpu --software <files>`
  (Windows' software renderer; it has no sphere raster). They follow the lanes as any test: a fresh device compiles its
  pipelines (a third of a second for a cartoon), so a test of several scenarios or images is medium and its file keeps a
  quick representative. The shards are by file, so a file over about two minutes there is split. What is drawn is the
  time there: images are of one sample unless a test asks for more (`createWebGPUPlugin`'s `multiSample`), and one
  `getImageRaw` waits for its levels and pipelines, no image or frame before it. The plugins of a worker share one
  context: a test counts what it adds to what is held at its start (others leave surfaces in its arenas; sets of poses
  by `watchPoseSets`), and clears the scenes it makes. A test's Dawn instance comes from `WebGPU.module` (one a process,
  never collected: `test-harness` `_spec` §9), never from the `webgpu` package itself. The visual smoke tests
  (`pnpm test:visual --tags smoke`, WebGPU against WebGL2) nightly, by hand and on a PR labelled `visual tests`
  (`visual-tests.yml`).
- **Not lanes**: the packages' opt-in tiers on the shared harness (`test-harness/`), by hand at checkpoints and never in
  CI: `test:perf` (allocation, the `*.quick.ts` cases: not the quick lane), `test:scaling`, `test:browser` and the heap
  guards (`test:heap`, `*.heap.ts`). See the [Seq\*](packages/seq/AGENTS.md) guide.
- **Files share their worker's module registry** (`isolate: false`: importing the libraries again per file was about a
  third of the run's CPU). So a file restores the module state it changes (a registry, a config default);
  `vitest.setup.ts` restores spies, stubbed globals and env and real timers after every file, and disposes the root
  scopes of the DOM runtimes a file left mounted (a view left listening on the document wakes up in a later file;
  jsdom's document emptied; `MOLSTAR_REPORT_ROOTS=1` lists where they were made). No `export *` inside an import cycle
  (`pnpm lint`, `scripts/workspace/export-star-cycles.mjs`): under Vite's module runner the names it re-exports depend
  on which file imported the cycle first. A file that mocks or resets modules (`vi.mock`, `vi.resetModules`) runs
  isolated, found by reading it; one that needs a fresh registry otherwise goes in `vitest.config.ts`'s `Isolated`, with
  why.
