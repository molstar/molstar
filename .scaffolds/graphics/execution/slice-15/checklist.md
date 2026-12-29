# Checklist: slice-15

<!-- Stage 0: the design -->
- [x] `loop.md` filled from the method's template for this work
- [x] Measured: every buffer by its use, the peak while loading, two more packs; the script kept
- [x] The design draft (the shared pose set, its order, who frees it, binding limits) and its review
- [x] GATE 0: questions 1–5 as recommended (the author: "Commit and start"); Stage 1: ROOM, PACK, SLOTS, SHARE

<!-- Stage 1: poses once -->
- [x] ROOM: a store's buffers sized to what its list brings, little to spare
- [x] IDLE: the surfaces' density texture let go once unused, on both paths
- [x] LARGE: a surface too large for a batch made in bricks, not over its whole grid (`drafts/large-surfaces.md`)
- [x] SLOTS: an object's instances and their poses' slots two numbers; timed (ends here if over 3 % slower), not shared yet
- [x] SHARE: a set of poses for a list's layers; posed anew, removed, near copies
- [x] STAMP: one number for a view, for what is shown and for a cull's data, in place of a dozen checks (the author:
      "Simplification first"); no picture changes (`drafts/one-stamp.md`)
- [x] STORE: values and poses once for a list's layers on the page store (`drafts/shared-store.md`)
- [x] CELLS: a copy's cell once a list, its drawn bit an object's; a build's boxes let go (`drafts/shared-cells.md`)
- [x] MARKS: a layer's colors and marks once for its objects on the page store (`drafts/shared-marks.md`)
- [x] GATE 1: figures, pictures; the lists' room built and dropped (copies missing for a frame), rotations and the
      tiles' last pages left (`drafts/gate-1.md`)

<!-- Last stage -->
- [x] GATE: last
- [x] After it, the author's word: an account of where the memory goes (`drafts/memory-account.md`), and marks made as
      something is marked off the store (`drafts/marks-off-store.md`)
- [x] BLOCKS, the author's word: a store page's tables smaller and once for the layers, the code simpler
      (`drafts/page-blocks.md`)
- [x] SERIAL, the author's word: the array that counts the copies not made where nothing reads it
      (`drafts/memory-account.md`)
- [x] FINALIZE: the unticked items run, cut or carried; reconcile; `foldback.md` with the author's decision; the gate;
      the record; `state.md`'s closing line; the next plan
