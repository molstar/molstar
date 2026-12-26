# Checklist: slice-12

- [x] GATE 0: the plan and its drafts as recommended (the author, 2026-12-24: "start building the other stuff we already reviewed"); no mocks

- [x] N70 a focused element removed leaves its root the keyboard's owner (`root-keys.ts`); two apps on a page still never both answer
- [x] **RUNS** (core) N61 `args`, `loading`, `cancellable`, `quiet` on a run; `manager.activity` by named keys
- [x] RUNS: N63 the `painted` port: a pressed lane run waits once; a script's, a beside run, a drag's never; a hidden tab does not hang
- [x] RUNS: Struct\* passes `painted`, keeps `cancellable` (`plugin.ts`, `commands/adapter.ts`), once the first-load lane is done
- [x] **ACTIVITY** (core) N62 an action's `busy`, `progress`; a returned promise; drawn by every part that takes an action
- [x] ACTIVITY: N63 every press answered in the next frame: each part's working look; switches and eyes by `Transactions`, pressed again they turn back
- [x] ACTIVITY: N63 one timing helper; N64 a button of words alone; N65 the footer keeps the focus
- [x] **EDITS** (core) `TxState.run` by the gesture; the first send after the paint, later ones after slow work
- [x] EDITS: `signal` to a send, `cancel` stops it; pressed again on its way
- [x] EDITS: every part that shows a key draws it on its way and failed; a removed row dimmed
- [x] **CONTENT** (normal) N66 `ContentState`, `ViewContent`
- [x] CONTENT: N67 `LazyPart`: loading, failed with Retry, tried again
- [x] **ROW-PARTS** (normal) N68 `ActionBar`: at most n, words dropped first, the rest in "…"
- [x] ROW-PARTS: N69 `ColorButton`: the tile, its picker in place, one gesture one step
- [x] ROW-PARTS: N72 `Button` gives words alone a look at rest, so no caller chooses it; a sweep of every `ghost` with a label; light, dark, high contrast
- [x] **SCALE-BAR** (normal) N71 the model and the part; the 1, 2, 5 rule into `@molstar/core`; the length of a pixel exported by `@molstar/graphics`
- [x] SCALE-BAR: Struct\*: `camera.perPixel`, the bar in the bottom row, `reservePx` gone; an exported image keeps its scale
- [ ] a story each in every theme; the mock deleted
- [ ] GATE 1: used in Struct\* (density, export, a chunk that fails); 150 and 400 ms judged by eye
- [ ] the measurements against the plan's budget
- [ ] FINALIZE
