# Checklist: slice-12

<!-- Stage 0: the design -->
- [x] `loop.md` filled from the method's template for this work
- [x] The design draft (bonds, two visuals over one cull, levels, both paths) and its review
- [x] The draft agreed, questions 1–5 answered as it recommends (bonds on demand)
- [x] The probe: cost and look, its code removed; the bond search kept (`particle-site-bonds.ts`)
- [x] GATE 0: Stage 1 picked. Its levels by area (1, 4, 36, 324, sticks to 0.34 Å a pixel) dropped after a look at the
      built version, a loose cloud of spheres: sticks to `sticksUntil` (1.15), at least two pixels wide, then spacefill's levels

<!-- Stage 1 -->
- [x] BALLS: the type, its levels, no occluder
- [x] STICKS: off the store, on demand
- [x] STORE: the companion; pictures as off the store, times in the draft (§5)
- [x] DOTS: `MG_1184`'s gone with the sticks kept for longer (no background within it, 0.05 to 2.5 Å a pixel, occlusion
      culling on or off, on the store or off); specks in `yeast_atoms_3x3x3`, balls of targets without bonds: spacefill's now
- [x] TESTBED: the action (ball & stick to 300 Å, then cartoon), images and timings of the packs (the draft)

<!-- Last stage -->
- [x] GATE: last
- [x] FINALIZE: the unticked items run, cut or carried; reconcile; `foldback.md` with the author's decision; the gate;
      the record; `state.md`'s closing line; the next plan
