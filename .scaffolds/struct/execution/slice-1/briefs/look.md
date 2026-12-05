# Lane LOOK: presets, themes, style layers, scene defaults

**Model**: strong (two registries and the engine's presets wrapped). **Base**: `struct-viewer` (`git reset --hard
struct-viewer` first, then `git log --oneline -1` shows the head commit your launch names, or a later one; stop
otherwise). Branch `struct/look`. Beside you: SESS, SEL.

**Why**: stage B, wave 3 ([plan](../plan.md)); [presets.md](../../../design/presets.md), [themes.md](../../../design/themes.md)
(models). Rows F-LOOK-1…3, F-ANNOT-1, F-STRUCT-5 (presets), plugin part ([slicing.md](../../foundations/slicing.md),
slice-1).

**Read first**: presets.md (What a preset is, Applying a preset, The registry, The engine's presets wrapped, The
automatic choice, Saved presets); themes.md (Themes are providers, Color on a target, Style layers are nodes over
targets, The look's defaults, Presets and themes); [commands.md](../../../design/commands.md) (Running from a host:
`group`, a lane command composing others); ui's `commands/_spec` §4.6 (`group`); the code mocks
`code/api/{presets,themes}.ts`, `code/examples/{presets,themes}.ts`.

**Items**, a commit at each:

1. **Presets**: the registry, the engine's presets wrapped, keep-mine, the automatic choice, saved presets (on
   SECSTORE's stores); a preset run is a `group` (one step). Proof: `features/look/_test/presets.test.ts`, "a preset is
   one undo step".
2. **Themes as providers** with `applies` per structure (a choice's own `when`). Proof: tests.
3. **Style layers as nodes**; color by target compiled into a layer. Proof: tests.
4. **Scene defaults and overrides**. Proof: tests.
5. **Performance**: a pure preset's `build` on 10,000 atoms' facts (quick), 1,000,000 ≤ 16 ms (heavy). Proof: the plan's
   Measurements commands.
6. **Spec sections**: presets' and themes' plugin rows. Proof: the sections.

**How**: host neutral; module state (the engine's theme and representation registries are process-wide): three quick
runs, one shuffled; probes for typed commands; every number a configuration item.

**Where**: a worktree on `struct/look`. Touches `src/features/look/`, `src/models/look*`. Hot files never touched;
`spec.ts` lines in your report. Never touch the network.

**Checks**: `pnpm test:unit packages/struct/plugin` three times, one shuffled; `pnpm test:heavy
packages/struct/plugin/src/features/look`; `npx tsc -b`; `pnpm lint`; `pnpm format:check`;
`node packages/struct/_measure/sizes.mjs`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused.

**Report** (under 500 words): commits; each item with its proof; checks; numbers; `spec.ts` lines; drift and followups.
