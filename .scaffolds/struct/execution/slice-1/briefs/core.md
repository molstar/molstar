# Lane CORE: the plugin, its spec, the runner, the log and the test composition

**Model**: strong (the composition and the command runner: the API's core). **Base**: `struct-viewer` (`git reset
--hard struct-viewer` first, then `git log --oneline -1` shows the head commit your launch names, or a later one; stop
otherwise). Branch `struct/core`. Starts after GROUP's merge. Beside you: SCENE, SECSTORE (they build features against
your spec types and merge after you).

**Why**: stage A ([plan](../plan.md)): what every area registers into ([composition.md](../../../design/composition.md);
[commands.md](../../../design/commands.md); [reporting.md](../../../design/reporting.md);
[plugin-context.md](../../../design/plugin-context.md), The object, Lifetime, Commands and undo, Performance).

**Read first**: composition.md (The plugin spec, Ports and options, A feature, The default and the minimal spec,
Creation and disposal, Tests share one composition, Consequences); commands.md (One definition, Ids, Effects, Results
and errors, Running from a host or a test, History, Consequences); reporting.md (Two code systems, One log);
plugin-context.md; [packages.md](../../../design/packages.md) (Layers, Enforcing the layers, Folder layout); ui's
`commands/_spec` §4.6–4.7 as GROUP left them; the code mocks `code/api/{plugin,spec,commands,reporting,config}.ts` and
`code/examples/{composition,plugin-context}.ts`; the spike's `measure-startup.ts`, `measure-checkpoint.ts`.

**Items**, a commit at each:

1. **`createStructPlugin(spec, options?)`, `dispose`** (Creation and disposal: check, compose, create, models, commands,
   ready; reverse on dispose; a failed creation undoes what it made, EC-241). Proof: `_test/lifecycle.test.ts`.
2. **The spec**: `StructPluginSpec`, `StructFeature`, `Feature.with(options)` (options as PD params, checked),
   `MinimalStructPluginSpec()`, `DefaultStructPluginSpec()` as the feature list (features others build register at
   merge), parts with ids, `null` removes, an unknown id fails (F-COMPOSE-1, 2, 4; EC-11, EC-12). Proof:
   `_test/spec.test.ts`, "every feature left out once still creates".
3. **The runner**: `plugin.commands` is ui's manager with the checkpoint as its `groupHooks` (one engine transaction, the
   plugin levels' revisions); a `commit` run one undo step; `changed: false` no step (EC-9); `history.undo`, `redo`,
   `go`; `config.history.limit` and `maxCheckpointBytes` (EC-130…132); the effect checked against what changed in
   development builds (`struct.command.effect`). Proof: `_test/runner.test.ts`, edge cases in titles.
4. **`plugin.api`** generated from the typed command map, `RunResult` by id, dry runs typed (F-API-2). Proof: a test and
   `src/_test/api-types.ts` with `@ts-expect-error` probes on each typed path (B3).
5. **The conformance suite** over the registry: params validated, `when`, results, the effect against what changed,
   undo of each `commit`; every later lane's commands enter it at merge. Proof: `_test/conformance.test.ts`.
6. **The log, results and codes** (reporting.md): issues as log entries, `struct.<area>.<what>` codes cataloged in the
   spec; `plugin.issues`. Proof: tests.
7. **`testStructPlugin(options?)`** (`@molstar/struct-plugin/testing`): the minimal spec plus what a test names, Node
   ports, a fixture asset manager, `manualClock()`. Proof: every test of this lane uses it.
8. **The spec skeleton**: `packages/struct/plugin/_spec/README.md` with every heading the designs' "In the specs" rows
   name; your sections written; `packages/struct/TODO.md` and `packages/struct/AGENTS.md`'s text in your report.
9. **Startup, heap, checkpoint** (Performance; Gate 0, 5): `_test/startup.test.ts` (the bare engine and the plugin in
   one process: ≤ 1.5× and ≤ 400 ms, medium, its bound in `itWithin` heavy; heap ≤ bare + 15 MB, heavy) and
   `_test/checkpoint.test.ts` (10,000 cells ≤ 50 ms, ≤ 20 MB, heavy); `plugin-minimal.ts` and `plugin-default.ts` in
   `packages/struct/_measure/`. Proof: the three commands of the plan's Measurements, their numbers.

**How**: host neutral (the keymap, storage and clock are ports); reuse ui's models (history, log, status) before new
ones (packages.md); module state: three quick runs, one shuffled; every number a configuration item (§parametrized).

**Where**: a worktree on `struct/core`. Touches `packages/struct/plugin/` except `src/engine/` and the feature folders
of SCENE and SECSTORE; `packages/struct/_measure/plugin-*.ts`. Hot files never touched (declare them): `package.json`s,
`biome.json` (the plugin's `noRestrictedImports`), the inventory, the root `tsconfig.json`, the lockfile, `.v6/`, the
work folder. A shape past the code mocks stops the lane; a small amendment goes in your report. Never touch the network.

**Checks**: `pnpm test:unit packages/struct/plugin` three times, one shuffled; `pnpm test:medium packages/struct/plugin`;
`pnpm test:heavy packages/struct/plugin/src/_test`; `npx tsc -b` (the probes fail as written);
`npx tsc -p packages/struct/storybook/tsconfig.json`; `pnpm lint`; `pnpm format:check`; `pnpm check:workspace`;
`node packages/struct/_measure/sizes.mjs`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused.

**Report** (under 600 words): commits; each item with its proof; checks with exit codes and counts; the numbers; the
hot-file lines; the code mock amendments; the changelog text (`struct-slice-1.md`); drift and followups.
