# slice-9: levels of detail

## Asked

- Levels of detail as one ladder of distances: "It would be good to have lod level X mean good at distance y for any
  data"; a target's stages by error, of any kind, in one cull. Gate 0: "Accept all, 4 lanes".
- After the four stages, from the yeast cell in the viewer: far levels drawn by a kind's own shader and objects instead of far spheres ("Could surfaces
  produces their own far octahedron so there's is no special handoff"); GPU geometry resident off the store ("for gpu
  geo nothing should be reuploaded, everything should happen on the gpu"); switches without a gap ("it is important to
  not have instances missing for a frame"); blob surfaces on the GPU; a pack's atoms read on the GPU.
- At the end: sparse targets' surfaces kept at coarse grids ("Should depend on atom radius and per surface params like
  probe and offset"), the review of it, GATE: last and the close.

## Decided

- The design agreed with every question as recommended (Gate 0); `design/levels-of-detail.md`.
- The moving instance's spread factor keyed by placement (GATE 1: "Left keyed by placement for now"); a followup.
- A far level is drawn inside the kind's own shader and render objects, not handed off to another kind's (the author:
  the main idea, the shape secondary); for surfaces and cartoons one octahedron of the target from 6 pixels
  (`lodFarPixels`) today. `levels-of-detail.md` §6 of the spec, the design marked built otherwise.
- Off the store every copy resident on the GPU, its level picked there; the store kept for more data than the GPU holds
  (the author). `particle-store.md`.
- "No sharing yet": one copy of a list's atoms, poses and colours for several representations measured and shelved.
- "the solidinterior is a new thing, should finish others first": its slowness a followup.
- A view within a particle budget settling by the camera's path: the policy left open (REPRO's second half carried).
- Coarse surface levels of a sparse target get radii offset per grid by the atoms' fill; a coarse model's own radii at
  the model layer a followup (the author). `particle-store.md`.
- No fold-back this run (the author).

## Delivered

| Lane | What | Commits | Verified by |
|---|---|---|---|
| Stage 1 | REPRO's colour, METRIC, SPREAD, STRIDES | `a76786fa1`, `cd1db76d2`, `a1a8ba8b4`, `d3c34281f` | reviews; GATE 1's checks and images |
| Stage 2 | LADDER, MAP: a member's stages by ranges in one cull | `01f650f4c`, `f3d9bf1f3` | reviews; GATE 2: quick 3,159, Dawn 634, the popping metric |
| Stage 3 | CORRECT, ORDER, GPU-SURFACE-OFFSET, EXTRAS, SPHERE-STEP, LADDER-RETIRE | `48e5163a3`, `84e68febb`, `b2e0e0cf4`, `11448e3bb` | reviews; GATE 3: the six ladder scenes |
| Stage 4 | FADES, RESIDENT, ATOMS, BLOBS, SWITCH, FAR | `00b94119c`, `7f68f4bdb`, `d1f29734f`, `6bb577a4f`, `a9427c8c7` | reviews; GATE 4: visual 1,390 of 1,391; the yeast cell turned at 58–60 frames/s; switches with no copy missing |
| Last stage | the novice pass and its fixes; full-size measurements; sparse targets' surfaces and the review's two fixes | `e55f517b1`, `cc7df3048`, `9db60f54d` | the novice's second pass; the yeast cell at every scale settled in 3.4 s; GATE: last (WebGPU 753, heavy, quick, medium) |

## Learned

- A level's quality is measured against the finest's look (pixels, area), not its parameters: the sparse targets'
  offsets came from the area a chain keeps, checked by eye.
- Drawn bounds must follow what is drawn, not what is built: an offset along normals made later moves a level past
  its bounds (the review's last finding).
- Full suites at the end only; a change runs what it reaches (the author). Not merged into the method (no fold-back).

## Left open

- The open items in `packages/graphics/TODO.md` (levels of detail, the page store, surfaces, switching).
- REPRO's budget policy, carried; its failing test `cd5f0acb7` on `lane/slice-9-repro-settle`.
- Lane branches not merged, kept: `lane/slice-9-ladder-meshes` (`7a78606ad`, set aside),
  `lane/slice-9-progressive` (`a81718a37`, progressive levels dropped), `lane/slice-9-repro-settle`. The merged lanes'
  worktrees are still on disk.
- Failing at the base, unchanged: the file-size check (four files), principles-ids (master's UI rules), three Seq\*
  and Struct\* time bounds in the heavy lane.
- Nothing is pushed. The next work is `slice-10`, its plan with what this one taught.

## Self-check

The principles did not change.
