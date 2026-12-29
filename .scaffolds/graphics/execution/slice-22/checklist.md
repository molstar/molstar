# Checklist: slice-22

<!-- Stage 0: the design -->
- [x] `loop.md` filled from the method's template for this work
- [x] FIGURES: each cull's time by layer, path and distance; what it reads and writes ([figures](drafts/figures.md))
- [x] TRIAL: the layers' distances tested by group on the store, in place of the skip on the CPU; copies in view found
      once not tried: at most 1.2 ms by the figures, under the stop
- [x] GATE 0: groups on both paths, each layer its own spheres, the store first; no cull shared (the author)

<!-- Stage 1: by the gate's choice -->
- [x] STORE: a group of 256 copies tested against the layer's distances too
- [x] OFF: groups of 64 copies, their spheres made with the cells, the copy dispatched over those left
- [x] REVIEW: one, and what holds of it fixed
- [x] CPU: the store's `predictRecords` made cheaper, a frame's CPU time on the cell 5.5 to 2.9 ms; reviewed

<!-- Last stage -->
- [x] LOOK: four packs, on and off the store; the author ("Looks good")
- [x] GATE: last ([figures](drafts/figures.md), "The last gate")
- [x] FINALIZE: the unticked items run, cut or carried; reconcile; `foldback.md` with the author's decision; the gate;
      the record; `state.md`'s closing line; the next plan: the author's choice, its candidates in `state.md`
