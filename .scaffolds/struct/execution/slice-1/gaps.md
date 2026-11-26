# Gaps: slice-1

Decisions made without the author (Running while the author is away) and questions for the next gate, each with
its recommendation. The author answers "as recommended, except …".

- **G-1 Tiled vs untiled compared by a tolerance** (CANVAS, 2026-11-25). On real hardware (Dawn, Metal) each tile's
  own projection draws object edges a pixel apart: 0–10 pixels differ on most cases, 163–178 on the gradients, never
  in a seam line. The test's "within one level a channel" became at most 0.1 % of pixels and 16 on any row or column.
  **Recommended**: accept (an edge, not a seam); the tolerance stays in the test's comment.
- **G-2 A tiled image drops an effect it cannot overlap** (CANVAS). At default zoom with targets capped at 4,096 the
  default occlusion (32 Å) reaches past a tile's overlap, so a tiled 8,192² export turns occlusion off with a warning;
  untiled images keep it. **Recommended**: accept for slice-1; slice-2 lifts it (a larger overlap or occlusion
  computed once over the frame), in `packages/struct/TODO.md`.
- **G-3 The minimal bound raised to +140 kB** (wave 4: HOVER's events and bindings in core, MolViewSpec's shared code,
  Export in the minimal spec), the sizes rule. **Recommended**: noted; measured +137.4 kB.
- **G-4 Headless screenshots draw no scale line** (ADAPTER's merge, the orchestrator). The Storybook's type check reached
  `packages/plugin/headless/src/screenshot.ts` for the first time: its default camera helper set `axes` off but not
  v6's `scale` line, which its type requires; `scale: off` added (a screenshot draws no gizmos). Before, the runtime
  kept the scale line's default (on). **Recommended**: accept.
- **G-5 The Storybook's real-plugin drift** (ADAPTER): the plugin has no DOM canvas host (the Storybook has its own
  until slice-2's viewer), no `models.audio`, snapshot steps do not drive the camera, markdown `!command` links are
  text; the plugin's policy does not refuse `fixture:../x` (the Storybook's asset manager does). **Done** at stage B's FIX: the camera on steps and the markdown links (click only). **Recommended**: the rest
  slice-2.
- **G-7 A task's cancel finds its run by state, not by signal** (CMD). ui's `CommandRun` exposes no signal, so a task
  claims the one unclaimed running run of its command (exact while one lane run runs at a time). **Recommended**: a
  `signal` on ui's `CommandRun` in slice-2 (a small `@molstar/ui` API addition), then a lookup.
- **G-6 The minimal bundle grows with every lazy feature of the default spec** (SEQ, VOLPART and their reviews). esbuild
  splits on every dynamic import in the module graph, whatever tree-shaking removes, and puts what a lazy chunk shares
  into the first load; the default spec's features are in the minimal entry's graph through `spec.ts`. Measured: SEQ's
  import alone +3.5 kB, VOLPART's +6.8 kB. **Done overnight** (SEQ's fix round; no API change but one subpath's): `MinimalStructPluginSpec` in its own
  module (`spec-minimal.ts`, a `./*` subpath), the minimal measure entry importing it and `createStructPlugin` by
  subpath; the root entry exports both as before; the `@molstar/struct-plugin/spec` subpath no longer exports the specs or the feature objects (`spec-default`, `spec-minimal` do). **Recommended**: accept; the measure now speaks for a host that imports
  by subpath. A host that imports the root pays the default spec's shared code; a `default-spec` subpath and a root
  without it is a public-API change, slice-2's question.
- **G-8 Volume streaming needs a canvas at construction** (VOLPART: the engine's streaming behavior takes `canvas3d`
  when made, so headless streaming fails without one; the test supplies a stand-in). An engine change.
  **Recommended**: slice-2, the engine's streaming over the camera model, not the canvas. With it: `VolumeStreaming.unregister`
  drops its queued and in-flight query and releases its `streaming` pending work (today a query queued at off, undo or
  dispose still runs against removed cells, its reads unbound so refused).
- **G-9 No `agent` origin in the plugin** (SEQ). An agent's Seq\* edit runs as `person`; a `StructOrigin` member
  `agent` (security.md's rules for it) is a public-API change. **Recommended**: slice-2, with the assistant's lane.
- **G-10 Most mocks show more than slice-1's plugin has** (MOCKS2, 2026-11-26). Of MOCKS2's nine, Shell swapped whole,
  StateTree and Volume in part; Selection, Sequence, Settings, Snapshots, StagePane and the command language stay on the
  fake plugin, each with its drift note: they run commands slice-1 does not build (measurements, `representation.show`,
  `sequence.add-track` and its family, `audio.*`, `pae.*`, `stage-pane.*`, `script.*`, `canvas.set-backend`) or show
  invented settings areas. So `support/fake-plugin.ts` stays (MOCKS2's item 3 not done) and GATE 3 plays the swapped
  mocks on the real plugin, the rest on the fake. **Recommended**: accept; each missing command a slice-2 row or the
  mock retired with slice-2's viewer (the mocks are slice-2's to retire).
- **G-11 The package's root exports less than a host needs** (EXAMPLES, 2026-11-26). Compiled against
  `@molstar/struct-plugin`, the examples reach `Ref`, `SceneKind`, `SessionKind`, `V5Translator`, `StructBehavior`,
  `Bindings`, `BehaviorParams`, `AssetManagerProvider`, `component`, `repr`, `StructPreset` and the features only
  through deep `./*` subpaths (`features/*/index`, `behaviors/types`, `session/types`, `look/presets`); the stock formats
  and presets as values, the `loci` entry and `PluginRegistryEntry` are missing. Shapes differ from the mocks:
  `Structure.with` does not exist (presets through `Look.with`), `Data.with`'s `formats` are registry entries and it has
  no `sources`, `Representation.with({ types })` takes entries, `repr()`'s `carbon` is `colorParams.carbon`, the
  registrar has no `mvsExtension`. **Recommended**: slice-2's first lane: the root's public surface (names a host
  writes, NAMES-style), the stock values and `loci`, then the examples import the root only; the shapes amended in the
  designs as built.
- **G-12 The minimal bound is full** (FINALIZE, 2026-11-26): +140.0 kB of +140.0 after the MolViewSpec parity, the playback
  bar and audio (+2.7 kB since MEASURE: snapshots stubs and events, the click-link gesture, the media port's stub).
  **Recommended**: slice-2's PUBLIC or CMDS trims first (the snapshots and audio stubs lazy, the codes' text by chunk),
  then the bound raised with its cause; no slice-2 lane lands while it fails.
