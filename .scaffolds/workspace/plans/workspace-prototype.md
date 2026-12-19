# Mol* v6 workspace prototype implementation plan

Status: implemented and locally verified structural prototype (2026-10-01). Hosted Linux/Xvfb unit tests and native
headless capture have passed. Consumer smoke checks run locally for now; CI retains unit tests, builds, and package
checks.

See [workspace-usage.md](../../../apps/docs/src/content/docs/v6/contributing/workspace.md) for commands and consumer examples, and
[migration-map.json](../../../scripts/workspace/data/migration-map.json) and [migration-symbols.json](../../../scripts/workspace/data/migration-symbols.json) for source ownership
changes.

This plan covers a packaging-first prototype of the repository architecture in
[architecture.md](design-architecture.md) and [summary.md](design-summary.md). It records the planning
decisions: distribution packages live under `distributions/`, plugin packages are grouped by family, all public packages
use lockstep versioning, and `smoke/` verifies consumer-facing ESM and packaging.

## 1. Outcome and scope

Remaining work is consolidated in [checklist.md](checklist.md). Public API changes are recorded in
[breaking-v6-changes.md](../../../.changelogs/v6/migration.md).

Produce a working pnpm workspace with physically separated packages, explicit dependencies, compiled ESM library
exports, source-based app builds, and a local CDN distribution package. Preserve current default plugin behavior,
rendering, transformer identifiers, and snapshot data.

The prototype established repository and package layout. It did not redesign the application UI or implement the full v6
plugin-composition proposal. Composition was implemented separately after the prototype; see the
[composition plan](../../engine/plans/plugin-composition.md) for its completion and acceptance evidence.

In scope:

- Package ownership, physical source moves, and an import/API migration map.
- Dependency cleanup required to build an acyclic package graph, including types exposed in declarations.
- pnpm workspace/catalog setup and direct dependency declarations.
- Compact wildcard ESM export maps with explicit aliases, TS/TSX exceptions, Sass/CSS mappings, and test exclusions;
  TypeScript project references and assets.
- Shared app tooling with app-owned configuration, dependencies, and scripts.
- Separate headless, MVS, extension, CLI, and server ownership.
- Colocated unit tests named `_test/<name>.test.ts`, with matching runner and package exclusions.
- Local packaging and consumer checks; shared release-version synchronization.
- Direct ESM consumption without consumer compilation/bundling, including a browser-ready module distribution and root
  `smoke/` fixtures.

Outside the structural prototype's original scope:

- Rendering-backend extraction and GL resource/pass/readback redesign: Alex's separate workstream. Full WebGPU and
  Blender integration are deferred beyond v6. See [webgpu.md](../../graphics/plans/design-webgpu.md).
- Plugin registry entries, empty registries, explicit base specs, registry-aware presets, slim-plugin bundle guarantees,
  and comprehensive transformer/catalog splitting: subsequently implemented in the composition workstream.
- Comprehensive convenience-barrel removal: remaining work is in the checklist. The `StateTransforms` facade was removed
  in plugin composition. Do not introduce new convenience barrels or compatibility shims.
- A broad test-runner migration and the full maintainer skills/documentation rewrite. Adapt existing checks where
  necessary for ESM.
- JSR publication, migration CLI implementation, downstream migration validation, automated publishing, and
  stable-release readiness.
- Fast types, `isolatedDeclarations`, blanket API annotations, and syntax rewrites. See
  [fasttypes.md](design-fasttypes.md).

This deliberately stages packaging before composition, unlike the full release sequence in the architecture design.
Completion means a working structural prototype, not completion of every v6 release requirement.

## 2. Target repository layout

```text
packages/
  core/
  io/
  model/
  graphics/
  plugin/
    core/                   # @molstar/engine
    ui/                     # @molstar/plugin-ui-v5
    headless/               # @molstar/engine-headless
  mvs/
    builder/
    runtime/
extensions/<name>/
apps/
  viewer/
  docking-viewer/
  mesoscale-explorer/
  mvs-stories/
examples/<name>/
servers/<name>/
cli/<name>/
distributions/
  molstar/
    package.json
    build/                  # generated, ignored by Git
      viewer/
      mvs-stories/
      esm/                  # browser-ready ESM modules, shared chunks, CSS
smoke/                      # private consumer fixtures and validation tooling
scripts/
.agents/                    # expanded maintainer skills are follow-up work
version.json                # canonical public release version
pnpm-workspace.yaml
tsconfig.base.json
tsconfig.json               # solution references
package.json                # private repository tooling
```

Each TypeScript library owns `src/`, generated `lib/`, `package.json`, and a composite `tsconfig.json`. Apps
additionally own HTML, themes, assets, and build configuration. Generated build output is disposable; manifests and
build/staging scripts are checked in. Reserve `dist/`, if used, for generated output.

`packages/plugin/` and `packages/struct/mvs/` are grouping directories without their own package manifests. Plugin core, UI,
and headless support remain separate packages at `packages/engine/{core,headless}`, `packages/plugin-v5/ui/`, with the npm names shown above.
Plugin core is the plugin runtime; `packages/core/` owns general utilities and primitives. Grouping does not change
dependency direction: UI and headless depend on plugin core, and plugin core depends on neither.

Workspace globs:

```yaml
packages:
  - 'packages/*'
  - 'packages/plugin/*'
  - 'packages/struct/mvs/*'
  - 'extensions/*'
  - 'apps/*'
  - 'examples/*'
  - 'servers/*'
  - 'cli/*'
  - 'distributions/*'
  - 'smoke'
```

`distributions/molstar/` publishes as `molstar`. Its repository location does not change installed
`molstar/build/viewer/` or `molstar/build/mvs-stories/` paths. Additional distributions get sibling directories,
manifests, and staging scripts. They assemble app outputs rather than maintain duplicate application source.

### Direct ESM consumption

Mol* builds release artifacts once; consumers must be able to execute the published JavaScript without their own
compilation or bundling step. Raw TypeScript/TSX execution is not the contract.

- Installed Node consumers import compiled library subpaths using normal package exports, without TypeScript loaders,
  source conditions, or path aliases.
- Browser consumers load ready-to-serve JavaScript modules and precompiled CSS from the distribution using native
  `script type="module"`. Provide documented URL entry points and an optional generated import map for supported library
  subpaths. npm export maps alone do not resolve browser imports.
- Generate browser modules from an explicit supported entry inventory. Resolve third-party dependencies into
  browser-compatible modules and reuse shared chunks so different entry points share Mol* state/transformer identities.
  Define a single React instance policy for UI entry points, including any external peers.
- Generate exact import-map entries from the export/output inventory; prefix maps alone cannot add `.js` to
  extensionless package subpaths. Do not rely on a remote CDN service to transform npm packages at request time for the
  acceptance checks.
- Preserve the classic-script distributions alongside this additive ESM output. Keep browser-only and Node/headless
  entry points explicit; ESM syntax does not make a module portable across environments.

The initial browser inventory must cover Viewer and a small application assembled from supported library entry points. A
Viewer-only bundle does not prove modular library consumption. Inventory expansion can follow package migration; avoid
independently bundling each package into copies of its shared dependencies.

## 3. Ownership and dependency rules

| Package                                          | Initial source ownership                                                                                  |
| ------------------------------------------------ | --------------------------------------------------------------------------------------------------------- |
| `@molstar/core`                                  | `mol-util`, `mol-task`, `mol-data`, CPU/general `mol-math`, `mol-state`                                   |
| `@molstar/io`                                    | `mol-io`, after separating model-aware writer integration                                                 |
| `@molstar/model`                                 | `mol-model`, `mol-model-formats`, `mol-model-props`, `mol-script`, excluding rendering/plugin integration |
| `@molstar/graphics`                              | `mol-gl`, `mol-geo`, `mol-theme`, `mol-repr`, `mol-canvas3d`, and relocated rendering/GPU helpers         |
| `@molstar/engine`                                | `mol-plugin` and `mol-plugin-state`, excluding reusable Node headless support                             |
| `@molstar/plugin-ui-v5`                             | `mol-plugin-ui`                                                                                           |
| `@molstar/engine-headless`                       | Headless context, capture helpers, and Node output handling                                               |
| `@molstar/mvs-builder`                           | Standalone schema, builder, serialization, validation, and validation/schema commands                     |
| `@molstar/mvs`                                   | MVS loading, annotations, and plugin integration                                                          |
| `@molstar/<name>-extension`                      | Individual extensions and their direct dependencies                                                       |
| `@molstar/viewer-v5`                                | Published Viewer API and application                                                                      |
| `@molstar/<name>-cli` / `@molstar/<name>-server` | Supported commands and servers                                                                            |
| `molstar`                                        | Assembled Viewer and MVS Stories CDN assets                                                               |

The layer direction is `plugin -> graphics -> model -> io -> core`, where an arrow means "depends on". Direct
dependencies on any lower layer are allowed. UI, headless support, extensions, and applications depend on the layers
they use; those layers must not depend back on their consumers.

Cross-layer-folder imports use public extensionless package subpaths, including self-imports inside a package. Relative
imports stay within a layer folder and use emitted `.js` specifiers. Package exports must handle TSX, cohesive directory
entry points, and CSS/assets explicitly. Source mappings must describe the same public API as compiled exports; they
cannot hide dependencies on unowned source.

Every direct npm importer declares its dependencies. Shared external versions live in the pnpm catalog. React/React DOM
are UI peers, with an explicit policy for consumer-facing React types. Declare `tslib` where emitted helpers require it.
Headless injected native modules remain optional peers. Native `gl` and `canvas` are opt-in peers in the rendering CLI
and Node examples too; the CLI declares its pure JavaScript codecs directly. Native test setup lives in ignored
`.cache/native` and is invoked explicitly in CI. Browser plugin/MVS imports must not acquire headless or MP4
dependencies.

### Initial boundary issues to resolve

The planning scan examined static imports/re-exports in the current source tree, including type edges and excluding
tests. It is a starting inventory, not a full runtime, declaration, or cycle audit.

| Crossing           | Examples                                                       | Resolution direction                                                                    |
| ------------------ | -------------------------------------------------------------- | --------------------------------------------------------------------------------------- |
| Core -> IO         | `mol-data/db/column.ts`, `mol-util/data-source.ts`             | Move general numeric/string/byte primitives into core; resolve tokenizer type ownership |
| Core -> graphics   | GPU Gaussian density and related math APIs                     | Move GPU helpers into graphics; keep their WebGL implementation                         |
| Core -> model      | `mol-util/param-definition.ts` uses query/script types         | Extract a suitable lower-level contract or move the domain integration                  |
| IO -> model        | CCP4 writer, ligand encoder, molecule writer integration       | Separate low-level encoding contracts from model-aware adapters                         |
| Model -> graphics  | Shape, particle transforms, locations, property visuals/themes | Separate domain data/computation from graphics integration                              |
| Model -> plugin    | Custom element property label-provider integration             | Move plugin integration above model or extract a lower-level contract                   |
| Graphics -> plugin | External-structure and related themes                          | Separate graphics provider logic from plugin state/query integration                    |

Converting an import to `import type` does not resolve a package-level declaration cycle. Record exact destination APIs
and imports in the migration map before rewriting their consumers. Avoid moving entire cohesive APIs merely to silence a
graph check when a small contract split would preserve useful ownership.

## 4. Versioning

Use one version across every public Mol* library, extension, Viewer, CLI, server, and Mol* distribution package. Start
the prototype at `6.0.0-dev.0`; subsequent development releases use `6.0.0-dev.N`. Unchanged public packages advance
with the release. Independent package versioning is deferred.

- `version.json` is the canonical release version, independent of the private root manifest. Each public manifest
  contains the synchronized concrete version.
- Internal dependencies use `workspace:*` in source manifests. Validate exact matching release versions in the packed
  manifests.
- A local synchronization command updates public manifests and generates the runtime version shared by library and app
  builds using only the version from `version.json`. Additional build identification metadata is deferred in the v6
  checklist. Version checks do not write generated metadata.
- A read-only check rejects inconsistent public versions, internal ranges, or missing public-package inventory entries.
  Include peer/optional internal edges.
- Private apps/examples/tooling are excluded from public version synchronization; their dependencies still use workspace
  references.
- Maintain one release changelog identifying affected packages. Public publishing and cross-registry release
  coordination remain separate follow-up work.

Lockstep versions and exact internal dependencies reduce accidental mixing; they do not prevent consumers from
explicitly installing conflicting release versions.

## 5. Implementation checkpoints

Use separate reviewable changes with working builds at each completed checkpoint. Do boundary cleanup in the existing
tree before physical moves where practical. Migration code may temporarily remain under `src/`, but each moved package
must have complete ownership and must not reach back into that legacy source tree. Update remaining callers in the same
change as each move; do not add old-path re-export shims. Couple moves that cannot otherwise produce a buildable
checkpoint.

### A. Baseline, inventory, and workspace foundation

- [ ] Capture a representative pre-migration Viewer render as a comparison baseline. Baseline typecheck, lint, and unit
      tests were captured; a pre-migration render was not captured, so the current browser fixtures provide functional
      evidence rather than a visual before/after comparison.
- [x] Create a reproducible source/package graph inventory covering imports, re-exports, dynamic loads, declaration
      dependencies, external imports, and assets.
- [x] Create the source/API migration map and explicit public/private package list.
- [x] Introduce pnpm, a pinned package-manager version, catalog, and lockfile; adapt current CI/install commands without
      requiring public publishing.
- [x] Add shared compiler configuration and local version sync/check tooling.
- [x] Establish the private `smoke/` harness and baseline fixture data; distinguish planned checks from checks that run
      against functional v6 packages.

Exit: a clean pnpm install reproduces current behavior, the audit is reproducible, and the first independent package
slice has an agreed ownership map. Do not count empty package directories as a functioning prototype.

### B. First functioning slice: core and IO

- [x] Resolve core reverse dependencies, including general parsing primitives, query parameter types, and extraction of
      GPU-facing math.
- [x] Resolve model-aware writer dependencies so IO can compile below model.
- [x] Move core and IO into their packages, rewrite all affected callers, and add direct dependencies, exports, assets,
      and project references.
- [x] Establish compiled ESM and declaration consumption plus source-condition bundling for these packages. Convert
      relative imports and affected barrels as required to make the slice independently usable.
- [x] Keep not-yet-moved code buildable using the packages' supported imports.

Exit: core and IO build without remaining `src/` dependencies, the package graph has no upward edges, and a clean packed
consumer exercises utility/task and parsing APIs through supported subpaths. Existing affected behavior checks pass. Run
the Node ESM, declaration, and packed-consumer smoke fixtures for this slice.

### C. Model, graphics, plugin, UI, and headless packages

- [x] Resolve remaining reverse dependencies and move packages in dependency order.
- [x] Preserve WebGL algorithms/shaders, Canvas3D behavior, representations, and current default registration. Limit
      graphics changes to ownership/import fixes.
- [x] Separate Node headless support and explicit MP4 integration from browser runtime ownership; preserve injected
      native-module support.
- [x] Keep default specs/catalogs owned by their packages. Track composition/barrel debt without promising slim bundles
      in this prototype.
- [x] Finish scoped imports, TSX exports, UI style exports/assets, and type dependencies.
- [x] Build moved packages with `NodeNext`, `verbatimModuleSyntax`, declarations, declaration maps, and the existing
      strictness settings; retain Node 22+.

During migration, retain existing compiler settings for unmoved code. If shared `verbatimModuleSyntax` reaches the
temporary CJS build, override it there to false. Remove the CJS build when all its callers/bins have migrated. Preserve
supported namespaces, enums, parameter properties, and current inferred API precision.

Exit: the library graph and emitted declarations are acyclic across packages; compiled plugin/UI consumers work;
representative structure loading, rendering, selection, and snapshot restoration retain baseline behavior. Browser
imports exclude headless/native/video modules.

### D. Per-app builds and distribution staging

- [x] Extract `scripts/esbuild/app.mjs` with source-condition resolution, SCSS, asset handling, version injection,
      production builds, watch, and serve support.
- [x] Move Viewer first; give it its own dependencies, entry points, themes, output configuration, and scripts. Preserve
      the published Viewer API.
- [x] Move the remaining apps/examples and remove dependence on the root `Apps` list and root dependency hoisting.
- [x] Create `distributions/molstar/` with an explicit staging/packing command that assembles freshly built Viewer and
      MVS Stories assets.
- [x] Preserve classic-script globals, output filenames, custom elements, HTML, CSS, themes, images, icons, and both
      installed CDN directory paths.
- [x] Generate browser-ready ESM modules/shared chunks, precompiled CSS, and the import map from the supported entry
      inventory; add no-build Viewer and modular library pages under `smoke/browser/`.

Exit: Viewer dev/build runs from its workspace package, app bundles build using source exports after deleting library
output, and a packed `molstar` distribution passes existing Viewer/MVS Stories API and asset smoke checks. The
repository root is not the published CDN package. Both browser smoke pages execute from packed artifacts on a static
HTTP server without a bundler, dev-server transformation, or consumer compilation.

### E. MVS, extensions, commands, servers, and complete workspace checks

- [x] Separate MVS builder/runtime ownership. Keep the builder independent of all Mol* packages and the runtime
      dependent on the builder rather than a copied API.
- [x] Move individual extensions and declare their direct imports/dependencies.
- [x] Package supported CLI/server entry points; assign shared server helpers and development-only generators explicit
      ownership rather than cross-package relatives.
- [x] Preserve executable names. Keep validation/schema commands with MVS builder; isolate rendering/native/video
      dependencies in the rendering CLI.
- [x] Convert affected `require`, path globals, scripts, and asset lookups to working compiled ESM execution. Never use
      typechecking alone as a bin-runtime check.
- [x] Finish root solution references and private tooling setup, remove obsolete monolithic build/CJS machinery, and
      verify all public package inventories.
- [x] Add workspace CI checks and short build/migration instructions. Record remaining v6 composition, publishing,
      migrator, and documentation work explicitly.

Exit: clean install/build/pack checks cover the complete workspace; source-built apps and compiled consumers both work;
relevant unit/browser/headless checks pass; supported bins execute from installed tarballs with their required assets.

## 6. Prototype acceptance

- [x] Root standard `smoke/` checks run locally against freshly built/packed output; a successful import alone is not
      the complete runtime assertion. Hosted checks passed once; consumer smoke checks now remain local to avoid
      Chromium setup in CI.
- [x] No cross-package relative imports or dependencies on unowned legacy source.
- [x] No package cycles, including dependencies needed by emitted declarations.
- [x] Every public package declares its direct runtime and consumer-facing type dependencies; every export resolves in
      its packed artifact.
- [x] Clean `tsc -b` builds produce ESM JS/declarations without stale output.
- [x] Source-condition app builds work without prebuilt library `lib/` directories.
- [x] Plain Node `.mjs` consumers execute installed package exports with no loader.
- [x] Plain browser HTML/JavaScript consumers exercise Viewer and modular library ESM without consumer builds, with
      successful module/assets requests and no uncaught runtime errors or duplicated shared module instances.
- [x] Full default Viewer behavior survives representative loading/rendering, selection, and snapshot checks; no backend
      redesign is needed.
- [x] Native headless capture passed on hosted Linux/Xvfb. The capture fixture remains available locally; this macOS
      host returns no GL context. MVS validation passes without native rendering dependencies, and the base headless
      package has no automatic MP4 integration.
- [x] Packed distribution preserves Viewer/MVS Stories browser APIs and paths.
- [x] Public versions and packed internal dependency versions match `version.json`.
- [x] Required HTML, CSS, shader modules, images, and command data are present; tests/fixtures and unintended
      development files are excluded from tarballs.
- [x] Deferred architecture requirements remain documented as follow-up work.

Use existing meaningful tests and targeted consumer/build/browser fixtures. Do not expand this into a separate
test-framework project or add tests that merely mirror directory names.

## 7. Smoke-test organization

Use root `smoke/` for small integration fixtures that act like external consumers, not for moving the existing
unit/browser test suites. See [smoke/README.md](../../../smoke/README.md) for the fixture layout and commands. The harness
is a private workspace package; temporary installed-consumer projects are created outside the repository and must not
inherit workspace dependencies.

| Fixture                       | Executes against                              | Required evidence                                                                                                                           |
| ----------------------------- | --------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------- |
| Node ESM                      | Installed compiled exports                    | Task/utility execution, parsing/model results, supported subpath resolution, shared API identity                                            |
| Types                         | Packed declarations in a clean TS consumer    | Normal consumer typecheck without source aliases or ambient root dependencies                                                               |
| Browser ESM                   | Statically served packed browser distribution | Viewer and modular plugin creation, deterministic local structure loading/rendering, selection/state behavior, CSS/assets, shared instances |
| Source bundler                | Package source conditions                     | A small bundle builds without library output and resolves TSX/assets correctly                                                              |
| CLI/headless                  | Installed command/headless packages           | Validation/schema command output and capture with declared/injected dependencies; native checks in a suitable dedicated CI job              |
| Classic browser compatibility | Statically served packed classic outputs      | Existing Viewer/MVS Stories globals, APIs, custom elements, and assets                                                                      |

Commands are `pnpm --dir smoke smoke` for the standard suite and `pnpm --dir smoke smoke:node`,
`pnpm --dir smoke smoke:types`, `pnpm --dir smoke smoke:browser`, `pnpm --dir smoke smoke:source`, and
`pnpm --dir smoke smoke:headless` for focused checks. `pnpm --dir smoke smoke` prepares fresh package/distribution
artifacts, installs the packed dependency closure, then runs the standard fixtures; focused commands validate their
prerequisites rather than silently accepting stale output.

Install tarballs into isolated temporary consumers, with every relevant internal dependency resolved from the same
packed release rather than the registry or workspace. Run Node/types checks there so missing direct/type dependencies
cannot be satisfied by the root install. Serve browser fixtures and unpacked distribution assets using a plain static
server, with local pinned dependencies and fixture data.

Use meaningful result assertions, bounded timeouts, and nonzero failure exits. For browser runs, capture runtime errors
and failed module/asset requests, wait for a real loaded scene, and verify rendering/state behavior. Save diagnostic
logs/images on failure, clean up servers/temp consumers, and exclude generated smoke artifacts from Git and public
tarballs. Keep package-level unit tests where they belong.

## 8. Implementation evidence and release separation

The workspace inventory contains 69 packages, including 43 public packages. Production source has moved out of the
original monolithic `src/` tree. The structural work in checkpoints B–E is implemented; verification evidence and
remaining host-dependent checks are recorded below.

- Full lint and TypeScript solution builds pass.
- Jest: 131 suites and 1,477 tests pass; 11 suites and 14 tests skip.
- The source-condition app build succeeds with all 67 library output directories absent.
- Isolated packed Node ESM, strict declaration, source-bundler, and MVS CLI consumer checks pass.
- Workspace import/declaration graph and version checks pass for all 69 packages.
- Native unit tests and packed headless PNG capture passed on hosted Linux/Xvfb in run 36869833592. This macOS host
  cannot create a GL context. CI now retains native unit tests, while consumer smoke checks run locally.
- All 43 public tarballs pass version, dependency-range, bin, asset, and export target checks, including source/Sass
  conditions. Wildcard patterns are expanded against package files so every concrete conditional target is validated.
  Build metadata and source test fixtures are excluded.
- Compiled cif2bcif/cifschema and model/volume server command usage checks pass. Native rendering CLI startup is
  host-dependent and remains unverified locally.
- Packed browser fixtures pass for native ESM Viewer, modular plugin UI, classic Viewer, and classic MVS Stories. They
  exercise local structure loading and representations, selection/snapshot round trips, shared module identities, custom
  elements, and successful assets without runtime errors.
- No public publishing, deployment, or release branch changes were performed.

The original rollout gate is recorded in the architecture. Since this prototype, workspace/composition changes have
landed on `master`, 5.13.0 and 5.13.1 have been recorded in the release history, and `v5` exists for continuing fixes.
The default-branch rename, registry-name checks, publishing gates, and stable-release coordination remain separate
release work. They were not actions performed by this prototype plan.

The implemented locations are `distributions/molstar/` and `packages/engine/{core,headless}`, `packages/plugin-v5/ui/`, as shown in the
architecture. Keep future design references and build examples consistent with those locations and use the actual
filenames in `.v6/designs/` when updating links.

## 9. Implementation orchestration

Requested profile: Sol with medium reasoning as the primary orchestrator, using GPT-6 Luna subagents for bounded
implementation tasks. The primary model/effort is selected in the app; subagent model selection is explicit when
delegating work. This records the requested setup, not verification of the current primary model.

The orchestrator owns package-boundary decisions, API contract changes, migration ordering, shared configuration,
cross-package integration, and checkpoint acceptance. Delegate substantial independent work to Luna once its inputs and
acceptance criteria are clear, including:

- Read-only dependency, external-import, export, and asset inventories.
- Package manifests/configuration within an agreed ownership/export scheme.
- Mechanical moves and import rewrites for explicitly assigned file sets.
- Smoke fixtures, version checks, asset-copy/staging helpers, and documentation.

Each task receives the relevant plan/contract, exact file ownership, dependencies, required checks, and a request to
report changed files and verification results. Give workers focused context rather than the full conversation where
possible. Do not let concurrent workers rewrite overlapping files or independently invent package boundaries. Stage
broad source moves before parallel consumer rewrites.

Use up to three workers concurrently with the orchestrator under this session's four-agent limit, only where tasks are
independent. The orchestrator reviews all changes, resolves shared-file edits, runs integration checks, and updates
checkpoint status. Reassign ambiguous work to the orchestrator rather than repeatedly issuing mechanical fixes without
understanding the dependency problem.

## 10. TypeScript 7, Biome, and formatting

The workspace now compiles with native TypeScript 7.0.2 and uses Biome 2.5.15 for linting and code formatting. Prettier
3.9.9 formats Markdown, YAML, and SCSS. Repository-wide formatting is complete and enforced in CI; settings and the bulk
pass were committed separately. Source uses two spaces, with four-space nested blocks retained in MkDocs Markdown. The
bulk commit is recorded in `.git-blame-ignore-revs`.

- [x] Replace TypeScript 6.0.3 and JavaScript `tsc` with the TypeScript 7 native compiler. Update the shared catalog,
      package scripts, project-reference builds, declaration checks, and CI commands. Preserve strict type checking,
      ESM/source conditions, declaration output, package exports, and incremental rebuilds. The native compiler retains
      the `tsc` command. Workspace AST/config inspection uses the separate `@typescript/typescript6` compatibility API
      without compiling. Full declaration checking runs native builds of temporary config graphs with
      `skipLibCheck: false` and separate caches; CI now includes this check.
- [x] Replace ESLint and its TypeScript parser/plugins with Biome. Map the current lint rules and exclusions, document
      unsupported rules and their replacements, and update `pnpm lint` and CI. Configure formatting to preserve
      repository conventions and keep any broad formatting changes separate from the tooling migration. Remove the
      superseded ESLint configuration and dependencies. Biome 2.5.15 now runs through `pnpm lint` and existing CI;
      optional formatting and rule differences are documented in
      [workspace usage](../../../apps/docs/src/content/docs/v6/contributing/workspace.md).
- [x] After migrating the compiler, reformat the repository as the last step and enable formatting checks in CI. Choose
      companion tooling for formats Biome does not support (Markdown, YAML, and Sass/SCSS).
- [x] Verify a clean install, lint, unit tests, library/app/distribution builds, workspace/version checks, all public
      tarballs, and local consumer smoke checks. Compare fresh and incremental build times against the current baseline.

Biome checkpoint (2026-10-05): frozen offline installation and lint passed; Biome checked 1,825 files without
diagnostics. All 1,504 unit tests passed (14 optional native tests skipped). Temporary probes confirmed enforcement of
eval, Function construction, const declarations, and default exports, and that lint accepts unformatted code while
formatting remains a separate command.

TypeScript 7 checkpoint (2026-10-05): a fresh frozen-lockfile source install, lint, 1,504 unit tests (14 optional native
tests skipped), six workspace tooling tests, native full declaration checking, app/distribution builds,
workspace/version checks, all 43 public tarballs, and local Node/types/source/CLI/browser smokes passed. The full-check
regression tests verify reference graphs, inherited config settings, independent caches, and cleanup after compiler
failure/success.

| Local compiler measurement (67 projects, `skipLibCheck: true`) | TypeScript 6.0.3 | TypeScript 7.0.2 |
| -------------------------------------------------------------- | ---------------- | ---------------- |
| Forced rebuild (`pnpm exec tsc -b --force`)                    | 22.01 s          | 7.28 s           |
| Incremental rerun (`pnpm exec tsc -b`)                         | 0.48 s           | 0.45 s           |

A clean native `pnpm build:lib`, including version/asset staging, took 6.93 s. TS7's emit left the local
`import E = Encoding` namespace alias unqualified in `CifWriter`, causing the packed Node consumer to fail at module
load. Qualifying it as `CifWriter.Encoding` restores the TS6 emitted reference and preserves the public API. The
existing packed runtime smoke caught this despite passing source unit tests and compiler checks; all consumers passed
after the fix.

Baseline: a clean build of 67 TypeScript projects took about 2m 24s locally; the incremental rerun took 0.52s. Hosted CI
spent about 5m 41s on the library build, 8s on apps/examples, and 1s on distribution (run 36869833592). Record the new
measurements after migration rather than assuming a particular speedup.
