# Checklist: slice-1

<!-- Stage 0: the plan -->
- [x] GATE 0 ("As recommended"): the plan agreed, its eleven questions answered (the author's words in the tick's commit)

<!-- Stage A: what every area binds (waves 1–2) -->
- [x] **GROUP** (`2b94aef06`) (`briefs/group.md`, strong) ui's `group` with a bound `run`; `origin`, `gesture`, `onProgress` as `run`'s fourth argument; `changed?`; `when`/`check` as `detail`; ui `commands/_spec` §4.6–4.7
- [x] **ENGINE** (`b9168361d`) (`briefs/engine.md`, strong) the engine spec, the bridge, ports, settle and its counters, attach after load
- [x] **SIZES** (`b9ac59285`) (`briefs/sizes.md`, fast) the seq viewer's size green; ui's and Struct\*'s size commands
- [x] **CORE** (`99fb43995`) (`briefs/core.md`, strong) `createStructPlugin`, the specs, the runner over `group`, `plugin.api`, the conformance suite, the log, `testStructPlugin()`, the `_spec` skeleton, startup, heap and checkpoint tests
- [x] **SCENE** (`86434f48a`) (`briefs/scene.md`, strong) the scene model, the kind registry, the scene features, custom properties
- [x] **SECSTORE** (`a99989201`) (`briefs/secstore.md`, strong) the read policy, bounds, plain text, safe links; the stores and preferences
- [x] the spike branch `struct/spike` and its worktree deleted (Gate 0, 6; gone by wave 4, checked 2026-11-25)
- [x] GATE 1 ("As recommended", `gate-1.md`)
- [x] **FIX** (`f9ca7f69e`, `45e03868e`) (`briefs/fix.md`, fast) `fixes.md`'s open items after stage A

<!-- Stage B: the areas (waves 3–6) -->
- [x] **SESS** (`74973beb8`) (`briefs/sess.md`, strong) the session tree, save, open, the v5 translator, snapshots, the link table
- [x] **LOOK** (`28e6504c9`) (`briefs/look.md`, strong) presets, themes as providers, style layers, scene defaults
- [x] **SEL** (`145653331`) (`briefs/sel.md`, strong) the selection model, the target reader, focus, named selections, measurements
- [x] **BEHAVIORS** (`8293ae605`) (`briefs/behaviors.md`, strong) first-class behaviors in the designs and the code mocks (the behaviors drift note, resolved); the built code's reactions listed
- [x] **MOCK-B** (`1d5f8204e`) (fast, inline brief) SEL's, SESS's and LOOK's amendments in the code mocks
- [x] **BEHAVIORS-CODE** (`649e1c0b3`) (`briefs/behaviors-code.md`, strong) the behavior registry, `plugin.behaviors`, `StructFeature.behaviors`, overrides by id; the built code's reactions (SCENE's, SECSTORE's, wave 3's) as behaviors; after wave 3 merges
- [x] **HOVER** (`634f63eca`) (`briefs/hover.md`, strong) hover channels, marks, `plugin.events` complete, label lines
- [x] **DATA** (`599c9ef03`) (`briefs/data.md`, strong) the format registry, structures, trajectories, MolViewSpec
- [x] **CANVAS** (`8afff9a82`) (`briefs/canvas.md`, strong) look vs device, the camera, one image path, the export model, tiling
- [x] **SEQ** (`ec4c55cfb`) (`briefs/seq.md`, strong) the lazy sequence feature, SeqViewSpec, Seq\*'s headless subpath exports, the link
- [x] **VOLPART** (`8ee0c7747`) (`briefs/volpart.md`, strong) volumes, levels, streaming; particles as one area
- [x] **CMD** (`0e5245a2d`) (`briefs/cmd.md`, strong) the command menu's model, keys and bindings, tasks, `runTask`, busy
- [x] **TOOLS** (`6b167a7ad`) (`briefs/tools.md`, fast) shapes, unit cell, clipping, move, superposition, transforms, the state tree
- [x] **EXTHOST** (`5c0c0ed8d`) (`briefs/exthost.md`, strong) lazy stubs, the engine hook, extension session kinds, the places' models
- [x] **ADAPTER** (`20b8feffa`) (`briefs/adapter.md`, fast) the real plugin in the Storybook with a fixture set; the MolViewSpec stories on it (after DATA's `data.load-mvs`)
- [x] GATE 2 (decided as recommended overnight, `gate-2.md`; the author's to reverse)
- [x] **FIX** (`45c3f44b3`) (`briefs/fix.md`, strong this time) `fixes.md`'s open items after stage B

<!-- Stage C: the mocks on the real plugin (wave 7) -->
- [x] **MOCKS1** (`c56485b96`; most mocks on the fake plugin, G-10) (`briefs/mocks.md`, fast) the first half of the mocks on the real plugin
- [x] **MOCKS2** (`754425e3b`; the fake plugin kept, G-10) (`briefs/mocks.md`, fast) the second half; `support/fake-plugin.ts` deleted
- [x] **EXAMPLES** (`c2e482a9b`) (`briefs/examples.md`, fast) `code/examples/` against `@molstar/struct-plugin`; the exported `api/` types deleted

- [x] **MDLINKS** (merged `da6adb288`) (`briefs/mdlinks.md`, fast) MolViewSpec's `[[label]](!cmd)` buttons in the markdown (the author, 2026-11-26)
- [x] **SCRUB** (merged `7d61a5757`) (`briefs/scrub.md`, strong) the playback bar: design, `@molstar/ui` component, bound in the stories (the author, 2026-11-26)

<!-- Last: use, measure, finalize -->
- [x] **NOVICE** over the mocks on the real plugin, its bugs reproduced before they are placed (partial; findings, `fixes.md`)
- [x] **MEASURE** every Measurements row by its command, at full size, alone (`064793df2`, findings)
- [x] GATE 3: the author played the MolViewSpec stories on the real plugin (2026-11-26: the button links and a playback bar, MDLINKS and SCRUB); the other mocks played at slice-2's view lanes
- [x] **MVSPARITY** (merged `4f503b19b`) (`briefs/mvsparity.md`, strong) a MolViewSpec story draws as in Mol\* and Prism: a parity test over every story's snapshots, every difference fixed; `MVSRuntimeRegistry` registered first (`f49d11185`); a click on a label or primitive applies its `snapshotKey` and runs its `markdownCommands` (the author, 2026-11-26)
- [x] **AUDIO** (merged `a471a655f`) (`briefs/audio.md`, strong) `models.audio`, `audio.*`, a media port, stop-on-step; the audio bar in the Story card (the author, 2026-11-26)
- [x] **SCRUB2** (merged `78b546c6f`) (`briefs/scrub2.md`, strong) the playback bar's first iteration: compact with an expandable scrubber, its place reconciled with the Story card (configurable), its own icon, keys as a behavior, no animation controls where there is none (the author, 2026-11-26)
- [x] FINALIZE (2026-11-26, the record `records/slice-1/2026-11-26-slice-1.md`): the unticked items run, cut or carried; reconcile; `foldback.md` with the author's decision; the gate;
      the record; `state.md`'s closing line; slice-2's plan
