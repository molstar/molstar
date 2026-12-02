# Lane SCENE: the scene model and the scene features

**Model**: strong (the scene model is what every view and command reads). **Base**: `struct-viewer` (`git reset --hard
struct-viewer` first, then `git log --oneline -1` shows the head commit your launch names, or a later one; stop
otherwise). Branch `struct/scene`. Starts after ENGINE's merge; beside CORE and SECSTORE. You build against the frozen
API's types (`code/api/`); your merge waits for CORE's, then you take its `testStructPlugin()` and register your
features (your lines in `spec.ts` go in your report).

**Why**: stage A ([plan](../plan.md)); [scene-model.md](../../../design/scene-model.md) (the scene is derived, the
engine's tree is the truth). Rows F-SCENE-\*, F-STRUCT-1…9, F-COMP-\*, F-REPR-1…11, plugin part only
([slicing.md](../../foundations/slicing.md), slice-1).

**Read first**: scene-model.md whole; [plugin-context.md](../../../design/plugin-context.md) (The models, Guardrail 2,
Performance: scene derivation); [commands.md](../../../design/commands.md) (Ids, Effects, Params: desired state, the
commands by area for structure, component, representation, camera); [composition.md](../../../design/composition.md)
(A feature); the code mocks `code/api/{scene,models}.ts`, `code/examples/scene-model.ts`.

**Items**, a commit at each:

1. **The scene model** derived from the engine's tree through ENGINE's bridge: node kinds and the kind registry,
   naming and collisions, visibility, the current structures (F-STRUCT-8). Proof: `models/_test/scene.test.ts`.
2. **Features `Data`, `Scene`, `Structure`, `Component`, `Representation`, `Camera`** with their commands (desired
   state, never toggles; EC-9 "the same call twice changes nothing"). Proof: a test file per feature; each command in
   CORE's conformance suite.
3. **Components hold targets**, never atoms; switches over the structure hierarchy (scene-model.md, Components; The
   structure hierarchy). Proof: tests.
4. **Custom properties' lifecycle and facts**, lazy contents computed off the frame (Custom properties; Lazy contents
   and facts). Proof: tests; the heavy row below.
5. **Performance**: scene derivation ≤ 1 ms at 10,000 cells (quick, `itWithin`), scaling to 100,000 (heavy); facts of
   1,000,000 atoms off the frame, Entities of 2,000 chains under a frame (heavy). Proof: the plan's Measurements
   commands, their numbers.
6. **Spec sections**: the plugin `_spec`'s scene sections (scene-model.md's "In the specs" rows). Proof: the sections.

**How**: host neutral; reuse `@molstar/core` (`data/int`, `data/util`) before helpers; module state (the kind registry):
three quick runs, one shuffled; probes for the typed commands added to `src/_test/api-types.ts`; every number a
configuration item.

**Where**: a worktree on `struct/scene`. Touches `src/models/scene*`, `src/features/{data,scene,structure,component,
representation,camera}/`. Out of scope: loads (DATA), presets and themes (LOOK), selection (SEL). Hot files never
touched; `spec.ts` and `bridge.ts` lines in your report. Never touch the network.

**Checks**: `pnpm test:unit packages/struct/plugin` three times, one shuffled; `pnpm test:heavy
packages/struct/plugin/src/models packages/struct/plugin/src/features/structure`; `npx tsc -b`; `pnpm lint`;
`pnpm format:check`; `node packages/struct/_measure/sizes.mjs`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused.

**Report** (under 500 words): commits; each item with its proof; checks; the numbers; `spec.ts` and `bridge.ts` lines;
drift and followups.
