# Checklist: slice-4

<!-- Stage 0: the plan -->
- [x] `plan.md` written
- [x] GATE 0: the plan agreed, the queue frozen, its questions answered (the author, 2026-11-29: "Yes, as recommended")

<!-- Stage 1: performance and size -->
- [x] **HOVER-PERF** (`briefs/hover-perf.md`, strong, `d0c24ad54`) the hover's +4.25 kB a step back to its baseline; `canvas-marks.test.ts`'s hovered bond
- [x] **TRIM** (`briefs/trim.md`, Sonnet, `aaad11a08`) the reporting catalog lazy, `behaviors/registry.ts` split, the stubs' start cost, the files past 800 lines

- [x] **HOVER-PERF-2** (strong, `3497e0b24`, the author: "Yes, in slice 4") the engine labels highlights only for a consumer: a hover with a focus at the baseline

<!-- Stage 2: shared patterns and Scene -->
- [x] **UI-FIX** (`briefs/ui-fix.md`, strong, `82370a761`) a Select's disabled options with a reason, the overlays' dismissal rule, the busy card on the canvas, Help's clicks table, Snapshots' list gap, Superpose's empty band
- [x] **SCENE-FIX** (`briefs/scene-fix.md`, strong, `863c143d9`, `f1c299b2a`; items 1–2 not reproduced or not found: slice-5) a Scene row's click closing the panel, Select mode squeezing Scene's panel, an extension row's compact body, Assembly symmetry's preset and axes

<!-- Stage 3: Clipping and History -->
- [x] **CLIPPING-3** (`98008c449`) (`briefs/clipping-3.md`, strong) one representations field (a summary, a checklist with All and None, labels, search), `clipping/index.ts` split, CLIPPING-2's section into the designs
- [x] **HIST-LOG-2** (`544b8980a`) (`briefs/hist-log-2.md`, strong) the Log with History, its filters a few icons and a popover; History's and the legends' words

<!-- Stage 4: data and order -->
- [x] **DATA-FIX** (`9f6234d89`; item 3 to slice-5) (`briefs/data-fix.md`, Sonnet) the sniffers on a truncated BinaryCIF header, `maxBytes`' reason, bad params `invalid` before the lazy part, a level drag's end message, the confidence track's band edges
- [x] **ORDER-FIX** (`0369d6845`; items 1, 2, 5 not reproduced) (`briefs/order-fix.md`, Sonnet) the shuffled export test, Seq\*'s `pairs-filter-bins`, the stand-in's marker transformer, `webgpu-bundle-frag-depth` under load

<!-- Last: measure, finalize -->
- [x] **the measurements**: the hover's allocation at its baseline (940 B a move with or without a focus, 1,228 through the engine; `test:perf hover` 6 passed); the plugin's minimal +137.3 of +147 kB (9.7 kB headroom); the app's start 4,912,854 of 4,915,000 B and the single file 8,622,788 of 8,625,000 B (both raised in the slice after the lanes' trims: the start 4,945,000 → 4,910,000 after TRIM → 4,915,000; the single file 8,600,000 → 8,625,000)
- [x] GATE: the author looks at the fixed items in the app (the author, 2026-11-30: "there are problems, but we will categorize and fix everything as part of slice 5": all carried to `../slice-5/feedback.md`)
- [x] FINALIZE: the unticked items run, cut or carried; reconcile; `foldback.md` with the author's decision; the gate;
      the record; `state.md`'s closing line; slice-5's plan
</content>
</invoke>
