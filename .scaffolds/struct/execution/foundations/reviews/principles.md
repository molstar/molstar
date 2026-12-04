# Review of the `foundations` drafts: principles, testability, speed

Reviewer lens: does the design follow the principles (`.scaffolds/principles/*`, the Struct\* manifest, root
`AGENTS.md`), is it testable, is it fast. Read fully: README, plugin-context, packages, composition, commands, session,
events, presets, scene-model, selection, security, persistence, reporting; skimmed: storybook, interaction, views,
canvas, themes (perf/config parts). Facts checked against the repository where a draft makes a claim about it.

Severity: **blocks-review** (must be settled before the drafts are promoted), **should-fix**, **nit**.

## A. Architecture

### A1. DOM defaults inside the headless plugin — blocks-review
- **Drafts**: plugin-context.md (Ports: `clock` default "`@molstar/ui/dom`'s `DomHost`", `files` default "an anchor
  download", key scoping by "`@molstar/ui`'s `data-msui-scope`"), composition.md (`StructPluginOptions.clock`/`files`
  defaults; `domCanvasHost(...)` in the plugin's code mocks; `browserStorage()` IndexedDB/`localStorage`/`BroadcastChannel`).
- **Rule**: manifest §headless-plugin ("every model, manager and command … runs in Node with no DOM"); packages.md's own
  lint forbids `@molstar/ui/dom*` in `packages/struct/plugin/**`; §dependencies-passed-in.
- **Issue**: the plugin's *defaults* need the DOM, so either the lint fails or the defaults are not where the drafts say.
  `createStructPlugin(spec)` "alone works in both" cannot be true with a DomHost default.
- **Suggestion**: plugin defaults DOM-free (clock on `performance.now` + `setTimeout`, files → bytes returned, storage in
  memory, no key scope). Browser adapters (`domClock`, `downloadFiles`, `domCanvasHost`, `browserStorage`) live in
  `@molstar/struct-viewer` (or a `struct-plugin/browser` subpath with its own lint row), and `createStructViewer` /
  the app pass them. Key scope is the viewer's. Add a quick test that imports `@molstar/struct-plugin` in plain Node
  (no jsdom environment) and creates `MinimalStructPluginSpec()`: the only check that catches transitive DOM touches the
  lint cannot see (engine, graphics imports).

### A2. Two truths: the engine's state tree vs the session tree; writers that bypass the bridge — blocks-review
- **Drafts**: plugin-context.md (Ownership: "State tree (data): engine, used directly; `models.scene` derives from it");
  session.md ("the session tree is the truth; the state tree is its runtime … a command never edits the state tree
  directly"; "changes outside the commands … are read back into the session tree as a patch on the next settle");
  scene-model.md ("derived from the session's `data` level"); presets.md (wrapped presets build on "a scratch branch of
  the state tree"); session.md MolViewSpec (the MVS runtime builds cells in the engine and writes its snapshot list).
- **Rule**: §executors-not-truth (reconciliation is a pure function of the effective state; executors never become the
  truth), §declarative-representations, §one-path-to-behavior.
- **Issue**: the ownership table and session.md disagree on who owns the data. And the bridge is bypassed by design
  in the common paths: every MVS load, every wrapped preset, the engine's own behaviors that add cells (focus
  representation, custom-property auto-attach, structure interaction behaviors) and every `engineHook`. "Read back on
  settle" turns the executor into a source of truth and needs a whole-tree diff at every settle: an O(tree) cost per
  settle that defeats the "derived per changed node" guard (scene-model.md) — an accidental O(n·commits)
  (§no-accidental-quadratics).
- **Suggestion**: settle it before slice 1 with a spike (F4). Either (a) the session tree is the truth and the bridge is
  the **only** writer: list each engine writer (MVS runtime, behaviors, wrapped presets, hooks) with how it becomes a
  patch or a `cell:ghost`/runtime-only cell the session ignores, and drop "read back on settle" (an outside write is a
  development-build error, counted); or (b) the engine tree is the truth, the session is serialized at save, undo via
  the engine tree snapshots, and scene-model derives from the engine. Fix plugin-context's table to match whichever.

### A3. Engine types on the public composition surface — should-fix
- **Drafts**: composition.md (`StructFeature.engine.registry: PluginRegistryEntry[]`, `behaviors: PluginSpec.Behavior[]`,
  `finalize?(engine: EnginePluginSpec)`, `engineHook(ctx)` with the engine), plugin-context.md Guardrail 1.
- **Rule**: Guardrail 1 itself ("nothing public returns or accepts a `PluginContext`…"); §interface-boundaries.
- **Issue**: every extension (≈17 in the app) pins engine types through the spec, so the replacement list's last row
  ("the engine as a whole") becomes a breaking change for every extension.
- **Suggestion**: move the engine-facing types to an explicitly unstable subpath (`@molstar/struct-plugin/engine`);
  drop `finalize` from the plain-data spec (or move it there); keep a count of engine touch points per extension in
  the replacement list so its cost is known.

### A4. Commands are not transactional; no dry-run — should-fix
- **Drafts**: commands.md (`run(args, ctx, signal)` mutates; "a throw … becomes `failed` …, the checkpoint restored";
  preview = highlight; `group` "restores the checkpoint").
- **Rule**: §safe-to-automate ("a command runs inside the transaction it is given and never commits on its own"; dry-run
  for mutating commands), §explicit-exceptions, §recorded-invocations (input hash).
- **Issue**: rollback-by-undo of an async engine build is not all-or-nothing (a half-built cell tree, aborted tasks);
  no dry-run, no idempotency keys, effects outside documents (storage, files) not outboxed.
- **Suggestion**: if A2 picks the session tree: a commit command **returns a patch** (or writes into a transaction
  draft); the runner validates, previews (dry-run = the patch), commits one patch through the bridge. This makes
  `group`, preview, undo and the recorded invocation fall out of one mechanism. If not adopted, record the exception
  in the plugin's `_spec` with the reason.

### A5. Effect taxonomy contradicts persistence and the plugin/viewer split — should-fix
- **Drafts**: commands.md (`settings.set` effect `commit` = "saved in a session"; `preset.save-current` "commit
  (storage)"; `view.open`, `view.reset-layout`, `view.next-theme`, `help.show` in the plugin with `needs: ['page']`),
  persistence.md ("a preference is never written into a session"), plugin-context.md (Layout: "not used").
- **Rule**: §command-reachable (declared effect), §three-state-places, §headless-plugin.
- **Suggestion**: add an effect `preference` (storage, after commit, never undone unless it changes the scene); have
  the viewer register the layout commands (`view.*`, `help.show`) into the same manager instead of the plugin knowing
  the viewer's tabs. Fix the safe-link list's `visibility.set` (no such id; `component.set-visibility`).

### A6. A page-global registry of persistence keys — should-fix
- **Drafts**: composition.md, persistence.md ("a second plugin with a key in use is refused at creation").
- **Rule**: §dependencies-passed-in (no globals); plugin-context.md "nothing is global".
- **Suggestion**: the check belongs to the storage adapter (a Web Locks / `BroadcastChannel` lease in `browserStorage`),
  not a module-level set in the plugin; in memory there is nothing to check.

### A7. No `test()`/`local()` composition; the app's root is not testable — should-fix
- **Drafts**: composition.md (app `src/index.ts` reads `location`, sets `window.molstar`; tests use ad-hoc
  `fixtureAssets`, `manualClock`), storybook.md (twins compose ad hoc).
- **Rule**: §one-composition-root, §compositions-are-values, §whole-composition-tested.
- **Suggestion**: `@molstar/struct-plugin/testing` exports `testStructPlugin(overrides)` (fixture assets with the
  `tests` policy, manual clock, memory storage, minimal spec by default) used by twins, conformance and stories;
  `apps/struct-viewer/src/compose.ts` exports `production(urlOptions)` that `index.ts` calls; a medium-lane test
  creates `production()` headless with fixtures and runs one command per area; a smoke on the built bundle.

### A8. History limits contradict each other — should-fix
- **Drafts**: plugin-context.md (`history.limit` 10 "a session checkpoint holds a tree; ten bound the memory"),
  commands.md ("past the size budget, steps stop being checkpointed", EC-132; config row "history size budget: the
  session's"), session.md ("a revision costs no copy. The size bound that turns undo off is not needed").
- **Rule**: §parametrized (a configuration row must point at a real item).
- **Suggestion**: with structural sharing, the count is a UX choice; remove EC-132 and the dangling row, or define the
  budget (bytes of unshared nodes) in session.md.

### A9. Error details and secrets — should-fix
- **Drafts**: reporting.md self-check ("covered by security.md's redaction of URLs in messages"); security.md has no
  redaction rule (only recents have "no credentials").
- **Rule**: §no-secrets-in-errors.
- **Suggestion**: add the rule (query strings and userinfo stripped from URLs in messages, log, events, `command`
  event args summaries) and a test in the hostile-fixtures set.

### A10. Stale tension — nit
- packages.md, Tensions: "`@molstar/ui`'s `commands` index re-exports a view". It does not:
  `packages/ui/src/commands/index.ts` is DOM-free with named re-exports; `help-view` has its own export path. Drop the
  tension and README question 22.

## B. Representations

### B1. Bulk data inside the session tree — should-fix
- **Drafts**: session.md ("declared columns for large arrays (raw data, per-atom values, a transfer function's points)
  are typed columns"; MessagePack when a column exceeds 64 kB), selection.md (measurement cells keep bundles),
  scene-model.md (components past 1,000 ranges keep a bundle).
- **Rule**: §bulk-data-not-nodes.
- **Suggestion**: payloads past a configured size (`session.inlineMaxBytes`) become content-hashed assets referenced
  by id (in the archive, held like files); the encoding switch is not the rule. Bundles stay inline only under the bound.

### B2. Snapshot steps "a patch … (no base)" and transitions through the bridge — should-fix
- **Drafts**: session.md (Snapshots; "frames played by interpolation apply their patch as a preview").
- **Rule**: §ops-address-by-id / §idempotent-ops (a patch needs a base to apply and to be detected stale);
  §transient-overlay; §responsive-ui.
- **Issue**: a base-less patch cannot be checked; a transition frame per animation tick through session → bridge →
  state tree rebuilds representations per frame.
- **Suggestion**: a step's patch names its base (the previous step, or the story's base revision by hash); transition
  interpolation drives a runtime overlay (camera, transparency, params the engine can update without rebuild) and a
  budget per frame; anything else snaps.

### B3. Previews are mutations, not overlays — should-fix
- **Drafts**: presets.md (hover preview "applies its patch … and reverts it on leave"; wrapped presets build on a
  scratch branch), commands.md (preview), interaction.md (`preview` channel).
- **Rule**: §transient-overlay (`effective = committed ⊕ overlay`), §responsive-ui (no 50 ms long task).
- **Issue**: a surface preset previewed on a 4V6X-sized structure builds geometry on hover; a wrapped preset builds a
  whole branch in the engine. No cancellation or cost bound is stated.
- **Suggestion**: preview = an overlay reconciled with an `AbortSignal` cancelled on leave; a cost gate
  (`presets.preview.maxAtoms` or an estimate) above which the row shows a painted thumbnail instead; no hover preview for
  wrapped presets.

### B4. Derived concepts stored, stored concepts typed as derived — nit
- scene-model.md: a Components group's hidden set "kept on the group in the session" — groups are derived (not cells);
  store it on the structure node. presets.md: `PresetResult.nodes: SceneNode[]` uses the derived scene type (ids,
  versions, labels); it should be session (repr) nodes. §derived-data-outside.

## C. Testing

### C1. Twins in the quick lane each create a full plugin — should-fix (slow by waste)
- **Drafts**: storybook.md ("Twins are quick-lane tests unless their fixture is large"), composition.md ("every
  feature left out once" = ~25 default-plugin creations).
- **Rule**: root AGENTS.md (quick = well under a second a test; "a test slow by waste is fixed, not moved"),
  §proportionate-tests.
- **Suggestion**: measure plugin creation (minimal, default) in slice 1 and state the quick-lane budget; one plugin per
  file with a tested reset (`session.clear` restores the initial revision); twins use the minimal spec unless the story
  is about a feature; the leave-one-out sweep is medium with a quick representative (leave out one feature).

### C2. Ports without conformance suites — should-fix
- **Drafts**: plugin-context.md Ports; persistence.md (`StructStorage`); composition.md (only assets has a suite).
- **Rule**: §suites-next-to-ports, §applications-reuse-suites.
- **Suggestion**: suites for `StructStorage` (round trip, version, throwing, full, tab write), the clock (manual vs
  DOM), the files sink, the canvas host (attach, detach, resize, context loss), and `StructExtension` (stub vs loaded,
  unload undoes registrations). The command-registry conformance suite (commands.md) gets a lane: quick per command
  with a tiny fixture, medium for undo of every commit command.

### C3. Fixtures for the 1M-atom and 4V6X representatives — should-fix
- **Drafts**: selection.md, interaction.md, presets.md, scene-model.md, canvas.md, themes.md.
- **Rule**: root AGENTS.md (no network; heavy lane for scaling), §performance-tested (a quick representative where
  the path is built).
- **Suggestion**: one named synthetic generator (seeded, million-atom mesoscale-like structure) in the test harness;
  heavy-lane bounds on it; quick representatives at 10–50 k atoms on committed fixtures. Name which fixture each guard
  uses.

### C4. The riskiest piece has no test plan — should-fix
- **Drafts**: session.md (the patch bridge: "measured first").
- **Rule**: §round-trip-equality, §conformance-suites, §honest-tests.
- **Suggestion**: a property test: a seeded sequence of patches applied through the bridge yields the same engine tree
  (transformers, params, order, refs) as building the final session tree from empty; quick with 50 steps, heavy fuzz.
  Plus: save → open → save is byte-identical; undo of every commit command restores the session hash.

### C5. Wall-clock behavior in label providers — nit
- interaction.md: a provider past `budgetMs` is skipped, three overruns disable it. Time-dependent behavior is flaky
  under load (§ci-enforces); measure through the clock port so tests drive it, and count rather than time in tests.

## D. Performance

### D1. Budgets are mostly unnamed — blocks-review
- **Drafts**: plugin-context.md ("bounds at every gate, set from slice 1's measurement"), packages.md (form "in one
  frame", no test), selection.md, presets.md, session.md (representatives without numbers or lanes).
- **Rule**: §performance-tested ("names the code path it covers and the test that holds it when it is written"; size
  targets at every gate), root AGENTS.md lanes; memory note: perf and allocation gates block merges.
- **Issue**: of the representatives the lens asks about, only hover (allocation), scene derivation (scaling) and canvas
  frame/export have a lane and a guard. Missing a number, a lane or both: startup, memory, **bundle size** (none at all,
  though lazy features rely on it), form rendering, selection on 1M atoms, preset build and preview, session
  open/save/translate, the bridge's commit overhead, undo, command run overhead at drag rate, restore-light writes.
- **Suggestion**: one Performance table in plugin-context.md (and viewer's), every row: path, fixture, lane, bound or
  "measured in slice 1, bound set at its close" with the measurement's date. Draft targets to start from: minimal
  create ≤ 1.2× bare engine time and heap (Node, medium; heavy `itWithin`); default create ≤ 2×; struct-plugin minimal
  bundle (gz) and app initial chunk with a size bound at every gate; bridge commit ≤ 1 ms + O(changed cells) on a
  2,000-cell tree; undo of a one-cell change O(1) in tree size (scaling, heavy); session open of 2,000 cells/20 steps
  (without engine build) ≤ 100 ms; v5 translate same; `ParamsForm` cartoon full form first render ≤ 16 ms, edit
  re-renders one field (quick, counted); keyword resolve on 1M atoms ≤ 16 ms (heavy), 50 k quick; catalog preset
  `build` on 1M facts ≤ 1 ms; facts once per structure version (counted).

### D2. The hover zero-allocation claim does not survive the model's shape — should-fix
- **Drafts**: events.md ("states … updated in place when unobserved: no allocation"; `HoverEvent` with `Target`,
  `label`), interaction.md (pick → normalize → compare → write), plugin-context.md guard.
- **Rule**: §zero-alloc-hot-loops vs §atomic-model-state ("snapshots are never mutated", one emission per change).
- **Issue**: a hover state `{ surface, viewId, target, label }` that is an immutable aggregate allocates per change;
  a serializable `Target` (address) and label lines are built per hover. "Updated in place" contradicts the ui rule.
- **Suggestion**: the hover model holds pooled internal `Loci` and a version; `target` and `label` are lazy getters
  computed on read (and label lines only after `labels.delayMs`); the guard bounds pick → compare → channel write,
  with a separate counted bound (one object per *change* of target) when read. Say which rule wins and why.

### D3. Whole-tree work per settle or per commit — should-fix
- **Drafts**: session.md (read-back diff on settle: A2), persistence.md (`restore` "after each commit, debounced",
  up to 10 MB).
- **Rule**: §no-accidental-quadratics, §responsive-ui.
- **Suggestion**: drop the read-back (A2); restore-light encodes off the main thread or in idle chunks, only changed
  subtrees (hash-skipped), with a quick allocation/time representative.

### D4. Drags as 60 commits a second — should-fix
- **Drafts**: commands.md (gestures run the command many times, coalesced into one step), packages.md form edits.
- **Rule**: §transient-overlay (drafts at interactive rate, exactly one commit), §performance.
- **Suggestion**: a drag/slider updates an overlay (or the engine's transient params) and commits once at release;
  `run`'s validation cost bounded per call (quick counted test) in either case.

## E. Parametrized

### E1. Literals without a configuration row — should-fix (each small)
- composition.md: "Live graphics contexts are bounded per page" (no number, no row); dependency reordering "with a
  warning" (fine) ; lazy load replay (no timeout row).
- session.md: v5 entries become patches "or a full state past a size ratio" (unnamed; reuse `session.stepForm`).
- commands.md: an old id kept as an alias "for one minor version"; `history.limit` range "1–100".
- interaction.md: "three in a row disable it".
- reporting.md: progress "at most once a frame".
- plugin-context.md: the bridge's coalescing window (one write per engine update) is fine; `engine.behaviors` default
  "the minimal set the spec's features list" has no list yet.
- Suggest: rows for each, or a line saying why it is a contract, not a parameter.

## F. Scope and risk

### F1. Moving `@molstar/plugin` and `@molstar/graphics` off rxjs in slice 1 is under-scoped — blocks-review
- **Drafts**: events.md (scope list), plugin-context.md Guardrail 4, packages.md (lint still exempts
  `src/engine/bridge*.ts` for rxjs — contradicts "no rxjs").
- **Facts** (counted in the repository): files importing rxjs — plugin/core 15, plugin/headless 2, graphics 27,
  plugin/ui 15, extensions 15, core/src 5, apps 5, **prism 143**. `@molstar/plugin` is a dependency of 33 workspace
  packages: every extension, `prism/viewer`, `mvs/runtime`, apps `viewer`, `docking-viewer`, `mesoscale-explorer`,
  `mvs-stories`, `prism-viewer`. events.md lists neither Prism nor the apps; "plugin/ui last (or never)" is not
  possible because the engine's exposed types change under it (core's `Observable` is not assignable to rxjs's).
- **Rule**: root AGENTS.md (breaking changes recorded; medium lane on every PR), §conformance-suites (operator
  semantics), §performance-tested.
- **Suggestion**: take it off slice 1's critical path. Slice 1 keeps one bridge module (already in the lint);
  the move is its own lane with a gate: an operator-semantics suite in `@molstar/core/reactive` run against rxjs as
  the oracle, all 33 dependents compiling and their medium lane green (or the interop applied at their boundary),
  the hover path's allocation and timing compared before/after, a `breaking-v6-changes.md` entry. Ask the author
  whether Prism is migrated or frozen on the interop until deleted.

### F2. Slice 1 is overloaded — should-fix
- **Drafts**: README (Q16: the complete params form "needed by the inspector in slice 1"), packages.md, session.md,
  events.md.
- **Issue**: slice 1 carries the rxjs move, the bridge and session-as-truth, `repr` runtime languages, the largest
  `@molstar/ui` addition, startup measurement and the inspector — before a structure is drawn.
- **Suggestion**: slice 1 = draw a structure headless and in a minimal viewer (order below); the params form and the
  inspector in slice 2.

### F3. The engine-wrap fallback's trigger is circular — should-fix
- **Drafts**: plugin-context.md (replacement list: "startup or memory past the budget slice 1 sets").
- **Issue**: the measurement sets the budget it is compared against; the trigger can never fire.
- **Suggestion**: state the targets as ratios against a bare engine (D1) before measuring; also measure engine
  managers' live subscriptions after create (the "constructed but unused" cost) and after dispose (zero).

### F4. Session-as-truth fallback without criteria — should-fix (pairs with A2)
- **Drafts**: session.md Tensions, Gate 1.
- **Suggestion**: a slice-0 spike (two or three days, no UI) that (1) enumerates every registered transformer whose
  params are not plain JSON (`PD.Value`, `ValueRef`/`DataRef`, functions, live objects: bundle/selection-from-loci
  transforms, shape providers, MVS custom ones) with a plan per kind, (2) prototypes the bridge on 1cbs and a synthetic
  2,000-cell tree, (3) decides against stated thresholds (D1: commit overhead, undo cost, non-JSON kinds ≤ a handful
  with a translation each). If not met, the fallback is taken before slice 1, not discovered in it.

## Ranked top 10

1. **A2** Two truths and bridge bypasses (MVS runtime, behaviors, wrapped presets, hooks, read-back on settle) — blocks.
2. **F1** rxjs move under-scoped (33 dependents, Prism's 143 files, apps) and on slice 1's critical path — blocks.
3. **A1** DOM defaults (clock, files, storage, canvas host, key scope) in the headless plugin — blocks.
4. **D1** Performance representatives mostly without numbers, lanes or fixtures; no bundle-size or memory bounds — blocks.
5. **F4 + F3** Fallback criteria: spike on non-JSON transformer params and bridge cost; non-circular engine budgets.
6. **A4** Commands mutate and roll back by checkpoint; make a commit command produce a patch (dry-run, group, undo, record from one mechanism).
7. **B3 + D4** Previews and drags mutate the engine instead of an overlay; no cancellation or cost gate (preset hover on large structures).
8. **D2** Hover zero-allocation guard contradicts the immutable hover state and serializable payloads; redesign as lazy getters.
9. **A7 + C1** No `testStructPlugin()`/`compose.ts`; twins create full plugins in the quick lane (slow by waste); whole-app composition untested.
10. **B1** Bulk payloads (raw data, per-atom columns, large bundles) inside the session tree; make them hashed assets.

## Proposed order of the first two slices

**Slice 0 (spike, no UI, days)**: F4 — the bridge prototype, non-JSON transformer census, bare-engine baseline
(create time, heap, live subscriptions); the author decides A2 with those numbers.

**Slice 1: draw a structure, headless first.**
1. Packages, inventory, tsconfig refs, Biome rows; a plain-Node import test (A1).
2. `createStructPlugin` with DOM-free ports, `testStructPlugin()`, `MinimalStructPluginSpec` (core, data with
   mmCIF/BCIF, structure with two ported pure presets, representation, camera); the engine wrapped, rxjs through the one
   bridge file.
3. Commands: `CommandManager.run` (small `@molstar/ui` addition), results and the code catalog, the registry
   conformance suite (quick); `settle()`.
4. Session tree per the A2 decision: `data` level, save/open tree form, undo by revisions; the bridge property test (C4).
5. Scene model derived per node (quick 10 k representative, heavy scaling); hover model with the allocation guard.
6. `attachCanvas` + a minimal viewer: canvas, a load field, a custom-UI story in plain DOM; app `compose.ts`,
   medium composition test, smoke on the built app; startup, heap and bundle bounds recorded at the close.

**Slice 2: the viewer's spine.** `Target`, the reader and resolver, live and named selections, focus, highlight
channels and label lines; the `@molstar/ui` tree and the scene panel; history UI, toasts and tasks view; the complete
params form and the inspector (with its one-frame guard); the preset registry, `auto`, apply modes (previews behind
the overlay of B3); the default spec. In parallel, a separate lane: the rxjs move with its own gate (F1).
