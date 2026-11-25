# Lane ENGINE: the engine spec, the bridge, ports, settle, attach after load

**Model**: strong (the engine's core and two engine changes). **Base**: `struct-viewer` (`git reset --hard
struct-viewer` first, then `git log --oneline -1` shows the head commit your launch names, or a later one; stop
otherwise). Branch `struct/engine`. Beside you: GROUP, SIZES (disjoint files).

**Why**: stage A ([plan](../plan.md)); every area binds the engine through this lane's modules
([plugin-context.md](../../../design/plugin-context.md), Guardrails 1–4, Ports, Settle, Lifetime;
[events.md](../../../design/events.md), The engine and rxjs). The plugin package does not exist yet: create
`packages/struct/plugin/src/engine/` and the least of the package CORE completes (its `package.json` lines in your
report).

**Read first**: plugin-context.md (The object, Guardrails 1–5, Lifetime, Views, Ports, Errors, Settle: its counter
table); events.md; [canvas.md](../../../design/canvas.md) (Headless and the graphics context); slice-0's
[measurements.md](../../slice-0/measurements.md) (Settle sources; the bare engine); the spike's `spec.ts`, `wrap.ts`,
`settle.ts` (`git show struct/spike:spike/<file>`); the code mocks `code/api/engine.ts`, `plugin.ts`.

**Items**, a commit at each:

1. **The engine spec** (Guardrail 3): composed from the plugin spec's registry entries and the behaviors each feature
   lists; static behaviors always on. Proof: `engine/_test/spec.test.ts`.
2. **The bridge** (`engine/bridge.ts`, the only rxjs, Guardrail 4): engine streams to models and `plugin.events`, one
   model write per engine state update, zero live subscriptions after dispose. Proof: "one model write per update",
   "no subscription after dispose".
3. **Node-safe ports** (Ports): assets (wrapped by the read policy's seam SECSTORE fills), storage in memory, the
   manual clock driving the engine's loop through `tick`, files returning bytes, `headlessCanvasHost()` on request.
   Proof: a test per port in Node.
4. **The settle counters** (Settle's table): a public count in the engine for the task manager, its commands in
   flight, the focus representation, volume streaming, scheduled immediates and timers, a frame asked for; `settle()`
   with `timeoutMs`, `signal`, `frames`, `onTimeout`, naming what is pending. Proof: a counter test per source (the
   spike's `settle.ts` as tests), "settle names what is pending at its timeout".
5. **Attach after load, detach** (Lifetime: the engine change): the engine adds existing representations to a canvas
   attached later, and detaching keeps the scene; `config.views.max` 1 (`struct.view.unsupported`). Proof: tests in
   `packages/plugin` and the plugin's `engine/_test/attach.test.ts` (attach after a load draws it; native GL in the
   medium lane).
6. **Engine errors wrapped** at the bridge with a code and the engine message as detail (Errors). Proof: a test.

**How**:
- **host neutral**: the clock, storage, network and canvas are ports; the plugin's defaults import nothing of the DOM.
- **every engine consumer checked**: Prism, the apps and the plugin UI keep their behavior with attach and the counters;
  a signature change is a `breaking-v6-changes.md` line in your report; `.v6/changelogs/plugin-attach-canvas.md`'s text.
- **minimal code**: the engine's own types never cross the public surface (Guardrail 1).
- **its performance representative**: the bridge's write count (quick); the engine's startup not grown by the counters
  (`node packages/struct/_measure/sizes.mjs` once SIZES merged; the startup test is CORE's).
- **module state**: the engine's registries are process-wide: run the quick lane three times, one shuffled.

**Where**: a worktree on `struct/engine`. Touches `packages/struct/plugin/src/engine/`, `packages/plugin/**` and
`packages/graphics/**` (attach, counters only). Out of scope: tiling (CANVAS), the models (CORE, SCENE). Hot files never
touched: `package.json`s, `biome.json`, the inventory, the root `tsconfig.json`, the lockfile, `.v6/`, the work folder;
declare them. An engine change past attach and the counters stops the lane. Never touch the network.

**Checks**: `pnpm test:unit packages/struct/plugin packages/plugin packages/graphics` three times, one shuffled;
`npx tsc -b`; `pnpm lint`; `pnpm format:check`; `pnpm check:workspace`; `pnpm test:medium packages/struct/plugin`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused.

**Report** (under 600 words): commits; each item with its proof; each check with exit code and test count; every engine
consumer whose behavior changed; the hot-file lines; the changelog text and breaking lines; drift and followups.
