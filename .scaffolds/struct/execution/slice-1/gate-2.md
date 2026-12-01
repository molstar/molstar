# GATE 2: stage B (the areas)

**Decided as recommended** by the orchestrator (2026-11-26, overnight: the author, "run the loop to the finalize step
as overnight run"; loop.md, Running while the author is away). Every decision below is the author's to reverse:
**answer with "as recommended, except G2-n: …"**. "Measured" needs no answer unless a number is wrong.

Stage B is merged: SESS, LOOK, SEL, BEHAVIORS (design and code), MOCK-B, HOVER, DATA, CANVAS, ADAPTER, CMD, SEQ, VOLPART,
EXTHOST, TOOLS (`07f8f76d6`).

## Measured

On the merged tree with no lane running; load 4.7–5.5 (other sessions on the machine), so the timings are ratios
against the bare engine in the same process. Particle and Prism tests excluded throughout (the author: they allocate
tens of GB; Prism is being removed).

| What | Number | Budget | Command |
|---|---|---|---|
| plugin bundle, minimal | 1,170.4 kB gz: **+137.2 kB** over the engine | ≤ +140 kB (raised from +120 in wave 4, G-3) | `node packages/struct/_measure/sizes.mjs` |
| plugin bundle, default | 1,237.3 kB: **−30.9 kB** under the engine's default | ≤ +350 kB | the same |
| `@molstar/ui`'s headless models | 65.8 kB gz (commands 59.4) | < 203 kB min | `node packages/ui/_measure/sizes.mjs` |
| the seq viewer | 1,593.2 kB | < 1,600 kB | `node packages/seq/_measure/sizes.mjs --only viewer.ts` |
| startup, the cold process | bare 170.7 ms, plugin 193.8 ms: **1.13×** | ≤ 1.5×, ≤ 400 ms | `pnpm test:heavy packages/struct/plugin` |
| heap after startup | bare 17.8 MB, plugin 20.8 MB: **+3.0 MB** | ≤ bare + 15 MB | the same |
| checkpoint at 10,000 cells | restore **19.9 ms**, 10 kept ~0 MB | ≤ 50 ms, ≤ 20 MB | the same |
| session, 2,000 cells and 20 steps | 263 kB; save 102 ms, open 63 ms, translate 84 ms | ≤ 2 s | the same |
| sequence link, 50,000 residues | describe 5.5 ms, table 3.3 ms, a hover 1.3 µs | measured | `pnpm test:medium packages/struct/plugin/src/features/sequence` |
| allocation cases | 9 pass: hover 30.5 B a move with no listener (a microtask), camera mirror 0 B still, tasks' progress 0 B an update, tiles 0 B with no tiled list | 0 B or a stated constant | `pnpm -C packages/struct/plugin test:perf` |
| 4V6X 8K PNG; tiled 8,192² (Dawn, Metal) | ~2.1 s; 0.6 s, 418 MB of 604 | `maxPixels`' estimate | `pnpm native:run -- pnpm exec vitest run --mode heavy packages/struct/plugin/src/features/export` |
| quick lane | `packages/struct/plugin` 788 tests **4.8 s**; storybook 31 tests 2.1 s; `packages/ui/src/commands` 186 tests 0.6 s | under 2 s a folder (G2-6) | `pnpm test:unit <folder>` |
| medium lane, struct, ui, seq | 978 passed | green | `pnpm test:medium packages/struct packages/ui packages/seq` |

One quick-lane failure under load in the gate's run (the hover wall-clock test, `fixes.md`), green twice alone after.
Native GL never ran here (the author: left to CI); its WebGPU twin did, on Dawn.

**What the author can look at**: the headless image of 1CBS tiled and untiled (the WebGPU image cases, `features/export/_test/`);
a v5 session translated (`session/_test/`, SESS); the Storybook's `Struct*/Viewer/Design/Real plugin` and the six
`Struct*/Viewer/MolViewSpec stories`.

## G2-1 The amendments stage B made to the frozen API

Each landed with its design or spec line; none changes the composition. **Decided**: accepted as small amendments.

- HOVER: `HoverState.lines`, `LabelProvider.core`, `LabelContext.loci`, `GestureInput.count`, the `click-empty` key;
  the context's `input.registerHover` and `labels`; `StructBehaviorContext.hasCommand`.
- DATA: `StructSceneModel.deriveNow` (an exception to one derive per transaction, recorded); `arcp://` allowed only for
  an archive the plugin opened.
- CANVAS: `config.camera.durationMs` → `config.camera.transition.durationMs`; `StructFeature.settingsArea`; the
  context's `views` and `canvasEvents`; `config.export.tile.maxTargetPx`; `ExportModel.edit()`.
- CMD: `StructFeature.generated` (static prefixes) and `StructFeature.menu`; `plugin.models.tasks` a facade;
  `plugin.models.keys`; keys a default-spec feature; `config.keybindings` removed (the keys behavior's overrides).
- SEQ: `@molstar/seqx-viewer/headless`; the specs from `spec-default` and `spec-minimal` (G-6).
- VOLPART: `LoadVolumeArgs` gains `file`, `data`, `provider`, `binary`, `label`; streaming is `volume.set-streaming`
  (`mode: 'streamed'` dropped); `particles.focus` by index; the policy's `bindScope`.
- EXTHOST: **`plugin.extensions` (list, load, mount)**, new public API; a stub's commands declare `params` and `effect`.
- TOOLS: `shape.transform`, `shape.reset-transform`, `clipping.keep-whole`.

## G2-2 Engine changes asked for (none made)

**Decided**: none now; each a slice-2 lane item with its measurement.

- The canvas's click slop is hard-coded (mouse < 4 px, touch ≤ 4, XR 20): `config.interaction.clickSlopPx` reaches
  only forwarded gestures (HOVER).
- Volume streaming needs a `canvas3d` at construction; `VolumeStreaming.unregister` keeps its queued query (G-8).
- `StateBuilder` has no `retry(ref)`: TOOLS re-runs a failed cell by removing and re-adding it (TOOLS).

## G2-3 `@molstar/ui` and public-API questions

**Decided**: slice-2.

- A `signal` on ui's `CommandRun` so a task finds its run by lookup (G-7).
- ui's keymap and the menu's labels read one key per command; the plugin's table feeds ui's app layer for now (CMD).
- An `agent` origin in `StructOrigin` (G-9).
- A root entry without the default spec's shared code (G-6).

## G2-4 What the gaps list holds

G-1 (tiled vs untiled by a tolerance), G-2 (a tiled export drops occlusion at default zoom), G-3 (the bound raised),
G-4 (headless screenshots draw no scale line), G-5 (the Storybook's real-plugin drift), in [gaps.md](gaps.md), each
with its recommendation. **Decided**: as recommended there.

## G2-5 Drift between the built plugin and the design

The session's place (a `Session` feature, `session.transformers`, `models.session`'s shape, `config.session`'s items)
and `selection.set-granularity`'s gestures (`fixes.md`, MOCK-B). **Decided**: stage B's FIX amends the design to the
built shape where the built one is the better (a design line each), or moves the code; the mocks follow.

## G2-6 The quick lane's time for the plugin folder

`packages/struct/plugin` takes 4.8 s for 788 tests (about 6 ms a test) against "under 2 s a folder". **Decided**: read
the rule per feature folder (each under 2 s), not the package; no test moves lanes for it.

## G2-7 Wave 7 and the rest

**Decided**: stage B's FIX on `fixes.md`'s open items (the MolViewSpec step not applying its scene first; the tests that
fail by order; the hover clock; the drift above), then MOCKS1, MOCKS2, EXAMPLES, NOVICE, MEASURE; GATE 3 waits for
the author (deferred, not passed); FINALIZE prepared.

## Where each answer goes

G2-1 into the plan's Re-plan line and the code mocks (MOCKS, EXAMPLES); G2-2 and G2-3 into slice-2's plan and
`packages/struct/TODO.md`; G2-4 stays in `gaps.md`; G2-5 and G2-7 into stage B's FIX brief; G2-6 into the loop's
Checks line at FINALIZE's fold-back.
