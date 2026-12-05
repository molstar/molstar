# Plan: slice-1

The loop is [loop.md](loop.md); the items are [checklist.md](checklist.md).

Work id `slice-1`. **The whole headless plugin**: a host creates `@molstar/struct-plugin` in Node, loads structures,
volumes, particles, MolViewSpec and SeqViewSpec, selects, runs and undoes every command, saves and reopens a session
(v5 translated), exports an image headless (tiled); the author plays every mock on the real plugin. Written from the
slicing plan's row ([slicing.md](../foundations/slicing.md), "slice-1: the whole headless plugin") as GATE 1 amended
it: its first lane is `group` and `run`'s additions on `@molstar/ui`'s manager ([gate-1.md](../slice-0/gate-1.md), G1-5,
G1-6; [packages.md](../../design/packages.md), What `@molstar/ui` gains), where the slicing plan said "`@molstar/ui`:
nothing". The author: "the whole plugin should work headlessly with UI being a thin layer" (the manifest, Adaptations).

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `foundations` (closed, [record](../../records/foundations/2026-11-25-foundations.md)) | the designs agreed | 24 designs, every view's mock, the patterns, the code mocks, the slicing plan |
| `slice-0` (closed, [record](../../records/slice-0/2026-11-25-slice-0.md)) | nobody new; the API frozen | the engine measured headless, the budgets numbers, ui's **now** rows, the policy in core |
| **`slice-1`** (this) | a host creates the whole plugin in Node | every model and command headless; every mock on the real plugin |
| `slice-2` | the author uses `apps/struct-viewer` | the shell and every view, the mocks of built views deleted |
| `slice-3` | extensions plug in | Model Archive and the command language as the pattern, then the rest |
| `slice-4` | hosts and the close | embedded, the element, URL parameters, accessibility, every budget at full size |

## The designs

Lane ids are one word (the features check reads `[A-Z][A-Z0-9]+`).

| Design | Lanes |
|---|---|
| [commands.md](../../design/commands.md) (Running from a host or a test, Results and errors, History, Consequences 5) | GROUP, CORE, CMD |
| [packages.md](../../design/packages.md) (What `@molstar/ui` gains: the slice-1 rows; Layers; Enforcing the layers; Folder layout) | GROUP, CORE, SEQ |
| [plugin-context.md](../../design/plugin-context.md) (the object, Guardrails 1–5, Lifetime, Ports, Errors, Settle, Commands and undo, Performance) | ENGINE, CORE |
| [events.md](../../design/events.md) | ENGINE, HOVER |
| [composition.md](../../design/composition.md) (The plugin spec, A feature, An extension, Lazy, The default and the minimal spec, Creation and disposal, Tests share one composition) | CORE, EXTHOST |
| [reporting.md](../../design/reporting.md) | CORE, CMD |
| [scene-model.md](../../design/scene-model.md) | SCENE, VOLPART |
| [security.md](../../design/security.md), [persistence.md](../../design/persistence.md) (models) | SECSTORE |
| [session.md](../../design/session.md), [markdown.md](../../design/markdown.md) (model) | SESS |
| [presets.md](../../design/presets.md), [themes.md](../../design/themes.md) (models) | LOOK |
| [selection.md](../../design/selection.md) | SEL |
| [interaction.md](../../design/interaction.md) | HOVER |
| [formats.md](../../design/formats.md) | DATA, SEQ, VOLPART |
| [canvas.md](../../design/canvas.md) (headless) | ENGINE, CANVAS |
| [extensions.md](../../design/extensions.md) (host, headless) | EXTHOST |
| [storybook.md](../../design/storybook.md) (the code mocks, Headless twins, Fixtures) | ADAPTER, MOCKS1, MOCKS2, EXAMPLES |

Features rows: headless-only rows (F-API, F-COMPOSE) move to built at their lane's merge; a row with a UI part waits
for slice-2 ([slicing.md](../foundations/slicing.md), slice-1 Gate). [features.md](../../design/features.md) has no
Design column, so `features-planned.ts --plan` cannot judge its rows: the orchestrator moves them by hand at each merge.

## How this work runs

- The method's loop with slice-0's fold-back applied (B1–B6, "Merge all"; [loop.md](loop.md)): every launch names the
  head commit and the lane checks it (B1); a lane touching module state runs its package's quick lane three times, one
  shuffled (B2); typed API paths get negative probes in the plugin's own tests (B3, the manifest's Adaptation); every
  Measurements row has a command, written before the lane that grows it (B4); a check red at the base gets an owner
  (B5: the seq viewer's size, SIZES); each gate sheet ends with where each answer goes (B6).
- **Three lanes at once** (the author, 2026-11-25: "Three at once"); 21 lanes in 7 waves.
- **The API's shape is frozen** (slice-0's Re-plan, the author: "the high level shape yes, small amendments are ok as
  needs arise"): a small amendment lands with its need, its design line and the code mocks in one change; a
  composition mistake is a drift note and the author's word.
- **Specs move with the code**: CORE writes `packages/struct/plugin/_spec/README.md` with every heading the designs'
  "In the specs" rows name; each lane writes its own sections; a design leaves `designs-in-specs.json`'s `pending` when
  all its rows resolve ([slicing.md](../foundations/slicing.md), Rules).
- **Tests share one composition**: `testStructPlugin()`, one plugin per quick-lane file, reset by `session.clear`
  ([composition.md](../../design/composition.md), Tests share one composition).

## Done when

- ui's `CommandManager` has `group` with a bound `run`, `run`'s `origin`, `gesture` and `onProgress` as a command's
  fourth argument, `CommandResult.changed`, and `when`/`check` returning `{ message, code, data? }` as `detail`; ui's
  `commands/_spec` §4.6–4.7 say so (its "Not here: `group`" line replaced) ([commands.md](../../design/commands.md),
  Running from a host; [packages.md](../../design/packages.md)).
- `createStructPlugin(MinimalStructPluginSpec())` and the default spec create in Node; every feature left out once still
  creates; the minimal one loads 1CBS, draws headless, undoes and saves ([composition.md](../../design/composition.md),
  Consequences).
- Every command of the registry passes the conformance suite (params, `when`, results, the effect checked against what
  changed, undo of each `commit`; [commands.md](../../design/commands.md), Consequences).
- A session saved by the default spec opens in the minimal one and saves again equal by value; v5 sessions translate
  ([session.md](../../design/session.md); [gate-1.md](../slice-0/gate-1.md), G1-3).
- A headless image of 1CBS: tiled equals untiled within one level a channel ([canvas.md](../../design/canvas.md)).
- `code/examples/` compile against `@molstar/struct-plugin`, its `api/` types deleted; `support/fake-plugin.ts` deleted;
  the author has played every mock on the real plugin.
- Every Measurements row within its budget, by its command; the seq viewer's size check green.

## Gate 0

Each with a recommendation; answer "as recommended, except …".

1. **`group`'s default hooks.** commands.md: "hooks default to the ones the plugin gave its manager", with no name for
   how. Recommended: a constructor option `new CommandManager({ groupHooks })`, read at each `group` call; no setter.
2. **A run's progress, seen by the plugin.** commands.md: "the manager passes one that updates the run's task", but ui
   has no tasks (reporting.md's tasks are the plugin's). Recommended: `CommandRun` gains `progress?: { current, max,
   label? }`, updated in `runs`; the plugin's `models.tasks` reads it; one more ui field, in GROUP.
3. **A group's `changed` and `describe` on a `{ message, code }` refusal.** Recommended: a group's `changed` is true when
   any inner run's was; `describe` returns the message as `reason` and the object as `detail`.
4. **`run`'s unchecked params** (ui `commands/_spec` §4.6: `mapped`, `conditioned`, colors, vectors and lists not checked;
   slice-0's followup gave it to slice-2's FORMS). Every host run of a representation's params passes through it in
   slice-1. Recommended: GROUP checks them in `validate.ts` (it owns `commands/` in this slice); FORMS keeps the form's
   own validation.
5. **Who writes the startup, heap and checkpoint tests.** slice-0's Gate 0 (3) named ENGINE, but `createStructPlugin`
   is CORE's. Recommended: CORE (bare engine and plugin in one process, for the ratio); ENGINE writes the bridge's.
6. **The spike branch.** Recommended: the scripts kept as the table below says; `struct/spike` and its worktree deleted
   once SIZES and CORE are merged, by this answer (nothing unmerged is deleted without the author's word).
7. **The seq viewer's size, red at the base** (1,592.8 kB against < 1,592.0 kB). Recommended: SIZES owns it in wave 1:
   trim or lazy-load first, else raise the bound with its cause in `sizes.mjs` (the author's standing rule: sizes grow,
   bounds move after a trim).
8. **Size commands.** Recommended: `packages/ui/_measure/sizes.mjs` (the headless models the plugin imports:
   `commands`, `history`, `log`, `status`, `forms`; and the `commands` folder alone) and
   `packages/struct/_measure/sizes.mjs` (the engine's minimal and default entries now, the plugin's from CORE), both in
   Seq\*'s `sizes.mjs` shape, each with a `size` script; by SIZES, merged before GROUP.
9. **Large lanes** (the slicing plan's Open 6). Recommended: split SEL into SEL (selection.md) and HOVER
   (interaction.md, events.md: three designs' cores in one lane otherwise); keep VOLPART whole (one area each, both on
   scene-model.md's lazy kinds).
10. **A walking skeleton** (the slicing plan's Open 1). Recommended: no; the mocks on the real plugin are the visible
    check.
11. **Designs leaving `pending`.** Nine designs have plugin rows only (canvas, events, interaction, persistence,
    plugin-context, reporting, scene-model, selection, session); nine also name the viewer's spec, which slice-2
    creates. Recommended: the nine leave `pending` as their rows land; the rest stay until slice-2.

**Where each answer goes**: 1–4 into GROUP's brief and commands.md (Running from a host), one commit; 5 into CORE's and
ENGINE's briefs; 6 into `state.md`'s Next and the record; 7, 8 into SIZES's brief; 9 into this plan's dated line (SEL
and HOVER briefs stand as written; merged back, HOVER's items join SEL's); 10 into the dated line; 11 into the loop's
merge step (the orchestrator, `designs-in-specs.json`).

## Testing strategy

- **Quick** (each lane, its folders): every area in Node on small fixtures through `testStructPlugin()`; one model write
  per engine update; scene derivation at 10,000 cells; the conformance suite over the registry, each lane's commands
  entering it at merge; each edge case its brief names in a test title; waits on `plugin.settle()`, never a fixed step
  ([slicing.md](../foundations/slicing.md), Testing lanes; [composition.md](../../design/composition.md)).
- **Negative type probes** (B3): `packages/struct/plugin/src/_test/api-types.ts`, compiled by the package's type check:
  a `@ts-expect-error` on each typed path (`run` without required args, a wrong arg, a dry run's value, `api.<area>`,
  `group`'s bound `run`); CORE writes it, each lane adds its commands' probes.
- **Module state** (B2): CORE, SCENE, LOOK, DATA, EXTHOST touch registries (the engine's and the plugin's): three quick
  runs of the package, one `--sequence.shuffle`.
- **Medium** (the orchestrator, merged tree, after every wave): 1CBS sessions over two cells; the startup bound; the
  mocks on the real plugin as story compositions; the headless image (native GL).
- **Heavy** (alone, at gates): scaling to 100,000 cells and 1,000,000 atoms; session open at 2,000 cells; checkpoint and
  heap; 8K and tiled renders.

## Stages and lanes

### Stage 0: the plan and the commands

Gate 0 answered; the briefs checked against the answers. No code.

### Stage A: what every area binds (waves 1–2)

| Wave | Lane | Model | Builds | Files owned |
|---|---|---|---|---|
| 1 | **GROUP** ([brief](briefs/group.md)) | strong | ui's `group` with a bound `run`; `run`'s `origin`, `gesture`, `onProgress` (fourth argument); `changed?`; `when`/`check` `{ message, code, data? }` as `detail`; Gate 0 1–4 (commands.md, Running from a host) | `packages/ui/src/commands/` |
| 1 | **ENGINE** ([brief](briefs/engine.md)) | strong | the engine spec, the bridge, Node-safe ports, settle and its counters, attach and detach after load (plugin-context.md, events.md) | `packages/struct/plugin/src/engine/`, `packages/plugin/**`, `packages/graphics/**` (attach, counters) |
| 1 | **SIZES** ([brief](briefs/sizes.md)) | fast | the seq viewer's size green; ui's and Struct\*'s size commands (B4, B5) | `packages/seq/**` (this stage), `packages/ui/_measure/`, `packages/struct/_measure/` |
| 2 | **CORE** ([brief](briefs/core.md)) | strong | `createStructPlugin`, the spec, `Feature.with`, the two specs, errors, lifetime; the runner over `group` (checkpoints, undo), `plugin.api`, the conformance suite; log, results, codes; `testStructPlugin()`; the `_spec` skeleton; startup, heap, checkpoint tests (composition.md, commands.md, reporting.md) | `packages/struct/plugin/` but `engine/` and others' feature folders |
| 2 | **SCENE** ([brief](briefs/scene.md)) | strong | the scene model and kind registry; `Data`, `Scene`, `Structure`, `Component`, `Representation`, `Camera` features; custom properties (scene-model.md) | `src/models/scene*`, `src/features/{data,scene,structure,component,representation,camera}/` |
| 2 | **SECSTORE** ([brief](briefs/secstore.md)) | strong | the read policy, bounds, plain text, redaction, the unknown-hosts model, safe links; stores on memory storage, preferences (security.md, persistence.md) | `src/security/`, `src/persistence/`, `src/features/{security,settings}/` |

GROUP merges before CORE starts (CORE's runner is `group`). SCENE and SECSTORE build against the frozen API's types
and merge after CORE. **GATE 1** ends the stage; **FIX** after it if `fixes.md` has items.

### Stage B: the areas (waves 3–6)

| Wave | Lane | Model | Builds (rows: the slicing plan's) |
|---|---|---|---|
| 3 | **SESS** ([brief](briefs/sess.md)) | strong | the session tree, save, open, clear, partial open, archives, held files, the v5 translator; snapshots, playback, transitions, the link table (session.md, markdown.md) |
| 3 | **LOOK** ([brief](briefs/look.md)) | strong | presets (wrapped engine presets, keep-mine, saved); themes as providers; style layers; scene defaults (presets.md, themes.md) |
| 3 | **SEL** ([brief](briefs/sel.md)) | strong | the selection model, the target reader (MolScript, PyMOL on `queries`), focus, named selections, components from targets, measurements (selection.md) |
| 4 | **HOVER** ([brief](briefs/hover.md)) | strong | hover channels, marks, `plugin.events` complete, `models.hover`, label lines and their format (interaction.md, events.md) |
| 4 | **DATA** ([brief](briefs/data.md)) | strong | the format registry; structures, trajectories, MolViewSpec onto SESS's snapshots (formats.md) |
| 4 | **CANVAS** ([brief](briefs/canvas.md)) | strong | look vs device, the camera and its history, one image path, the export model, tiling in the engine's image pass (canvas.md) |
| 5 | **SEQ** ([brief](briefs/seq.md)) | strong | the lazy `sequence` feature, the structure adapter, SeqViewSpec loading, Seq\*'s headless subpath exports, the link both ways (formats.md, packages.md) |
| 5 | **VOLPART** ([brief](briefs/volpart.md)) | strong | volumes, levels, transfer function, streaming; particles as one lazy area (formats.md, scene-model.md) |
| 5 | **CMD** ([brief](briefs/cmd.md)) | strong | the command menu's model, keys and bindings, tasks with parent and children, `runTask`, busy (commands.md, reporting.md) |
| 6 | **TOOLS** ([brief](briefs/tools.md)) | fast | shapes, the unit cell, clipping, move, superposition, transforms, the state tree's model |
| 6 | **EXTHOST** ([brief](briefs/exthost.md)) | strong | lazy stubs, load and replay, all-or-nothing, the engine hook, session kinds and v5 translators per extension, the places' models (extensions.md, composition.md) |
| 6 | **ADAPTER** ([brief](briefs/adapter.md)) | fast | the real plugin in the Storybook: `support/real-plugin.ts` beside `fake-plugin.ts`, a fixture set (storybook.md) |

Order inside B: DATA after SESS (MolViewSpec onto snapshots); HOVER after SEL (targets); SEQ, VOLPART after DATA; CMD
after SEL; TOOLS after SEL; EXTHOST after DATA. **GATE 2** ends the stage; **FIX** after it if needed.

### Stage C: the mocks on the real plugin (wave 7)

- **MOCKS1**, **MOCKS2** ([brief](briefs/mocks.md), fast): each mock's fake plugin swapped for the real one, by halves of
  `_stories/mocks/` and `_stories/extensions/`; a mock needing what the API lacks is a drift note; `fake-plugin.ts`
  deleted with the last (storybook.md; [slicing.md](../foundations/slicing.md), Mocks).
- **EXAMPLES** ([brief](briefs/examples.md), fast): `code/examples/` import `@molstar/struct-plugin`; the `api/` types the
  package exports deleted, the rest kept until slice-2.

### Last: use, measure, finalize

**NOVICE** over the mocks on the real plugin ([slicing.md](../foundations/slicing.md), The novice pass), **MEASURE**
(every row below at full size), **GATE 3**, FINALIZE (the loop's).

## Gates

| Gate | The author plays or reads | The orchestrator measures |
|---|---|---|
| GATE 1 | a sheet: the minimal plugin's headless run (load 1CBS, a commit, undo, a group one step) by its tests' names; ui's growth; the numbers | ui and Struct\* sizes; startup, heap, checkpoint (heavy, alone); the quick lane's times |
| GATE 2 | the headless image of 1CBS, tiled and untiled; a v5 session translated; drift notes | every Stage B row below; medium on the merged tree; heavy alone |
| GATE 3 | **every mock on the real plugin**, real data, light and dark; the novice pass's findings | every row at full size; examples compile; F-API, F-COMPOSE rows built |

Each sheet ends with where each answer goes (B6).

## Measurements

Budgets from [plugin-context.md](../../design/plugin-context.md) (Performance) unless named. Each command from the root.

| What | Command | Budget | Stage |
|---|---|---|---|
| `@molstar/ui`'s headless models, gzipped | `node packages/ui/_measure/sizes.mjs` (SIZES) | GROUP ≤ +2 kB; no other lane grows it | A |
| the seq viewer, default | `node packages/seq/_measure/sizes.mjs --only viewer.ts` | its bound, green (SIZES); not grown after | A |
| `@molstar/struct-plugin` minimal / default over the engine, gzipped | `node packages/struct/_measure/sizes.mjs` (SIZES; CORE adds the plugin's entries) | ≤ +120 kB / ≤ +350 kB | A, every wave |
| startup, the cold process | `pnpm test:heavy packages/struct/plugin/src/_test/startup` (its quick representative: lifecycle creates both specs) | ≤ 1.5× bare and ≤ 400 ms | A (CORE), 3 |
| heap after startup | `pnpm test:heavy packages/struct/plugin/src/_test/startup` (heap guard) | ≤ bare + 15 MB | A (CORE), 3 |
| checkpoint at 10,000 cells | `pnpm test:heavy packages/struct/plugin/src/_test/checkpoint` | ≤ 50 ms, ≤ 20 MB retained | A (CORE) |
| bridge coalescing; subscriptions | `pnpm test:unit packages/struct/plugin/src/engine` | one model write per update; 0 after dispose | A (ENGINE) |
| scene derivation | `pnpm test:unit packages/struct/plugin/src/models`; `pnpm test:heavy packages/struct/plugin/src/models` | ≤ 1 ms at 10,000 cells; scaling to 100,000 | A (SCENE) |
| facts of 1,000,000 atoms; Entities of 2,000 chains | `pnpm test:heavy packages/struct/plugin/src/features/structure` | off the frame; under a frame (scene-model.md) | A (SCENE) |
| session open, 2,000 cells and 20 steps; save; translate | `pnpm test:heavy packages/struct/plugin/src/session` | ≤ 2 s (session.md) | B (SESS) |
| security bounds on the largest sessions | `pnpm test:medium packages/struct/plugin/src/session` | within bounds (security.md) | B (SESS) |
| a pure preset's build | `pnpm test:unit packages/struct/plugin/src/features/look`; heavy the same path | ≤ 16 ms at 1,000,000 atoms' facts; 10,000 quick (presets.md) | B (LOOK) |
| keyword resolution; toggles; marks | `pnpm test:heavy packages/struct/plugin/src/selection` | 1,000,000 atoms under a frame; independent of size; coalesced (selection.md) | B (SEL) |
| hover, the plugin's part; label providers | `pnpm -C packages/struct/plugin test:perf` (HOVER writes it) | 0 B with no listener, one object with one; < 0.1 ms (interaction.md) | B (HOVER) |
| sequence link | `pnpm test:unit packages/struct/plugin/src/features/sequence` | 50,000 residues measured; the link table once per structure (formats.md) | B (SEQ) |
| streaming and focus settle counters | `pnpm test:unit packages/struct/plugin/src/features/volume` | settle waits on both (plugin-context.md, Settle) | B (VOLPART) |
| 8K PNG of 4V6X; tiled 8,192² | `pnpm test:native -- heavy packages/struct/plugin/src/features/export` | within `config.export.image.maxPixels`' estimate, target capped at 4,096 (canvas.md) | B (CANVAS) |

## Order and parallelism

| Files | Owner |
|---|---|
| `packages/ui/src/commands/` | GROUP only (slice-1) |
| `packages/plugin/**`, `packages/graphics/**` | A: ENGINE (attach, counters); B: CANVAS (tiling) |
| `packages/struct/plugin/src/engine/bridge.ts` | A: ENGINE; B: the orchestrator, each lane's stream at merge (packages.md, Enforcing the layers) |
| `packages/struct/plugin/src/spec.ts`, the typed command map | A: CORE; after: the orchestrator, each lane's feature and commands at merge |
| `packages/struct/plugin/_spec/README.md` | CORE's skeleton; each lane its own sections |
| `packages/seq/**` | A: SIZES; B: SEQ (the viewer's headless subpath exports) |
| `packages/struct/storybook/src/_stories/support/` | ADAPTER, then MOCKS2 (the fake plugin's deletion) |
| `packages/struct/storybook/src/_stories/{mocks,extensions}/` | MOCKS1, MOCKS2 by halves |
| `packages/struct/storybook/src/_stories/design/code/` | EXAMPLES; an amendment before it, with the lane that needs it |

Never two heavy runs at once; measurements alone ([loop.md](loop.md), Gates).

## Hot files (the orchestrator's only)

`pnpm-lock.yaml`; every `package.json` (exports, `size` and `test:perf` scripts, the `"./<dir>/_test/*": null` entries);
`biome.json` (the plugin's `noRestrictedImports`, packages.md); `scripts/workspace/inventory.json`; the root
`tsconfig.json`; `storybook/packages.ts`; `.v6/changelogs/` (`ui-struct-slice-1.md`, `struct-slice-1.md`,
`plugin-attach-canvas.md`, `plugin-tiled-image.md`); `.v6/plans/breaking-v6-changes.md`; `packages/struct/AGENTS.md`,
`packages/struct/TODO.md`; `.scaffolds/struct/_checks/*.json`; the designs' Built notes; this work folder.

## The spike's scripts

| Script on `struct/spike` | Kept as | By |
|---|---|---|
| `measure-bundle.mjs`, `bundle-entry.ts`, `bundle-entry-default.ts` | `packages/struct/_measure/sizes.mjs` with the engine's entries | SIZES |
| `measure-startup.ts` | `src/_test/startup.test.ts`: bare engine and plugin in one process | CORE |
| `measure-checkpoint.ts` | `src/_test/checkpoint.test.ts` | CORE |
| `settle.ts` | a counter test per source | ENGINE |
| `ref-id.ts`, `params.ts` | the ref ↔ id map and save-then-open over the built-in transformers | SESS |
| `spec.ts`, `wrap.ts`, `run.mjs`, the `context.ts` probe | not kept: the engine spec, Vitest and the size scripts replace them; no engine change for managers (G1-4) | — |

The branch and its worktree go after SIZES and CORE merge (Gate 0, 6).

## Known risks

- **`group`'s join by signal** can deadlock or double-step: GROUP's tests name each rule of commands.md (Running from a
  host); a strong review.
- **Engine changes** (attach, counters, tiling) touch Prism and the apps: each consumer checked; a breaking line where a
  signature changes ([slicing.md](../foundations/slicing.md), Changelog).
- **The engine's global registries** (themes, representations, formats) leak between files: B2's shuffled runs.
- **The startup ratio is real only with every feature**: CORE measures the minimal spec; the default one is judged at
  GATE 3.
- **Native GL**: the headless image needs `gl`; the spike had none locally. CI's medium job has it.
- **Seq\* is another scaffold's package**: SIZES and SEQ change it; each change in Seq\*'s spec, its scaffold told in
  the record.
- **A mock needs what the API lacks**: a drift note, never a reach-around; GATE 3 asks.

## Out of scope

Every view and the app (slice-2); ui rows other than GROUP's; extensions' own entries (slice-3; EXTHOST uses a
stand-in); F-CMD-16, F-HIST-6, F-SESS-11, F-REPR-12 (the slicing plan, Deferred); the engine off rxjs.

## Followups taken

From slice-0's `state.md`: the seq viewer's size (SIZES); ui's size command (SIZES); `run`'s unchecked params (GROUP,
Gate 0, 4); region-view's axe flake (watched by every ui quick run); `visual-language.stories.tsx` and the dark stage
canvas (slice-2).

## Briefs to write

Written with this plan: GROUP, ENGINE, SIZES, CORE, SCENE, SECSTORE, SESS, LOOK, SEL, HOVER, DATA, CANVAS, SEQ,
VOLPART, CMD, TOOLS, EXTHOST, ADAPTER, MOCKS (MOCKS1, MOCKS2), EXAMPLES. At a gate: FIX, NOVICE's task scripts.

## Re-plan
- 2026-11-25, Gate 0 answered (the author: "As recommended"): the eleven questions as recommended. 1–4 in
  commands.md (Running from a host or a test; Results and errors) and GROUP's brief; 5 in CORE's and ENGINE's briefs;
  6: `struct/spike` and its worktree deleted once SIZES and CORE merge; 7, 8 in SIZES's brief; 9: SEL and HOVER split,
  VOLPART whole; 10: no walking skeleton; 11: the loop's merge step moves a design out of `pending`.
- 2026-11-25, CORE's review: the startup test builds bundles and spawns processes, so it is heavy (the root
  `AGENTS.md`'s lanes), with a quick representative (lifecycle creates the minimal and default specs); the
  Measurements row's lane follows.
- 2026-11-25, SCENE's engine change accepted (the author: "Accept it"): `@molstar/core`'s state builder gains
  `To.untag(tags)` (`f82f22064`), replacing SCENE's use of the private `updateTagged`; recorded in the changelog at
  SCENE's merge.
- 2026-11-25, stage A's fix point runs before GATE 1 (the checklist has it after): its seven items were known at the
  last merge, and the gate's sheet reads a tree without known order failures.
- 2026-11-25, GATE 1 answered (the author: "As recommended", [gate-1.md](gate-1.md)): stage A's amendments to the frozen
  API accepted; redirects fail closed until slice-2; a lighter `param-definition` import path in core is a slice-2
  lane; wave 3 (SESS, LOOK, SEL) starts.
- 2026-11-25, the author asked whether "focus on click" stays configurable: the designs say so (`config.bindings`,
  `config.interaction.clickMode`, `config.focus.*`), but no brief built the pointer bindings; HOVER's brief gains them
  (item 6), with the engine's own click behaviors left out so a click acts once.
- 2026-11-25, the author: first-class behaviors with register/update/unregister, "not hardcoded features"; features
  "an abstraction over the behaviors" (the behaviors drift note (resolved: composition.md, Behaviors)). A design lane (BEHAVIORS, strong)
  amends the designs and the code mocks before wave 4; wave 3 keeps its reactions behind one function each.
- 2026-11-25, the author: "you can run the behaviors design now": BEHAVIORS runs beside wave 3 (a fourth lane, design
  files only).
- 2026-11-25, the behaviors sheet answered (the author: "As recommended", [behaviors-sheet.md](behaviors-sheet.md)):
  B-1..B-8 as recommended; into composition.md's Tensions by BEHAVIORS' fix round.
- 2026-11-25, the author: the MolViewSpec example stories (`examples/mvs-stories`) also as Struct\* Storybook entries on the real plugin: ADAPTER's item 4; ADAPTER moves up to run once DATA's `data.load-mvs` merges (its other items need nothing later).
- 2026-11-26, GATE 2 decided as recommended overnight ([gate-2.md](gate-2.md); the author's "run the loop to the finalize step"): stage B's amendments accepted (G2-1); engine and ui asks to slice-2 (G2-2, G2-3).
- 2026-11-26, the author (GATE 3's play): MolViewSpec's button links, and a playback bar to scrub a snapshot animation in `@molstar/ui`, iterated on its look and place: MDLINKS, SCRUB before FINALIZE.
- 2026-11-26, the author: MolViewSpec stories look different in Struct\* (sizes, no surfaces, MOTM1's colors and background): the runtime's registry registered (`e25497a67`); MVSPARITY before FINALIZE.
- 2026-11-26, the author: MolViewSpec audio unsupported (AUDIO); a label's click does nothing (MVSPARITY's item 4); a step's title repeating its description's first heading (SCRUB's fix round: one of them shown).
- 2026-11-26, AUDIO's two design gaps (the author: "As recommended"): `options.media?: StructMediaPort` (none by default: `audio.*` unsupported), bytes read through the policy as `file`, `config.markdown.maxAudioBytes` 32 MB; the `snapshot` event added, the behavior `audio.behavior.stop-on-step` owned by the audio feature.
- 2026-11-26, the author ("yes with the titles"): the Story card drops its title when the description's first heading repeats it (case and spacing ignored, either a prefix of the other); the heading stays. SCRUB's fix round, a line in views.md's Story card.
- 2026-11-26, the author's answers to SCRUB's questions: compact, the scrubber expandable, top-left; loop override later (TODO); the animation's own icon; the card's or the stage's scrubber configurable, reconciled with hiding it on steps without an animation; keys as a behavior: SCRUB2.
- 2026-11-26, MVSPARITY's questions (the author: "As recommended"): a visual's link click runs as `person`, the document's commands it starts as `link`; name lookup covers size and volume themes too.
- 2026-11-26, the author ("Yes, both"): AUDIO's worktree restored (two Seq* files a mistaken stash pop left conflicted; the stash kept); the engine event `PluginState.snapshotApplied` accepted (additive, `@molstar/plugin`).
