# slice-10: a copy's visual effects

## Asked

- An interactive testbed first, then effects: "something like the automatic-lod preset but at mesoscale. Off and on the
  store"; "being able to create a variety of visuals effects", the content refined as it goes.
- That "an app can accurately control what visuals are visible together and how their display overlaps".
- On and off the store alike: "comparable perf and same features"; differences "ok as long as they are explained and
  inherent to the different methods".
- Fewer draw calls: "Goal is the drastically reduce number of draw calls for perf".
- The element colors' size on screen a param, not sudden at a hand-over; visuals and colors controlled "with the same
  metric".

## Decided

- Layers are written from boundaries and one overlap (`VisualBands`, `setParticleLayers`). `levels-of-detail.md` §1.
- A particle target fades its range by the copy by default (`lodFadeBy`), one boundary sphere a target for every kind
  (the author). `levels-of-detail.md` §1.
- The effects: Banded and Overlay; sharing between representations still set aside (GATE 0, as recommended).
- Stage 2: PARITY, OVERLAY, ALIKE (GATE 1, as recommended).
- Size classes for spheres and tubes from 500 targets on, on and off the store. `particle-store.md` §2.
- Copies past a region's room drawn in the same frame by a second cull (the author: "Second cull").
- Levels of color a slice of its own (GATE 2, the author).
- The testbed's action stays in the viewer until the levels of color are done (the author); their metric is decided in
  that slice.
- The three files past their size split before the close (the author: "Split now").

## Delivered

| Step | What | Commits | Verified by |
|---|---|---|---|
| COMPOSE, TESTBED | layers by distance and their mirror; the viewer's action | `767693618`, `34e5eef0c`, `cd095c563`, `2debc04a6` | the frame check by flat colors, every kind, on and off the store; a review |
| CULL, MEET | a layer out of its range culled; a range faded by the copy | `a983dac39`, `3442d9eca`, `67231a095` | copies counted on Dawn; reviews; the author in the viewer |
| BUILD, RESET | the store's surfaces built in batches, its ordering yielding; the camera kept over a switch | `f01b4d00d`, `460710e52`, `eeeab8d69`, `74ef14e80`, `f39b29510` | `yeast_atoms_3x3x3` 10.7 to 0.7 s; reviews |
| PARITY, cost | draws by size class, bookkeeping by what changed, room for copies | `2f971db53`, `5f5ddbd31`, `98634e037`, `270e69138`, `ac1e52f93`, `d38615cff`, `a7ecafa62`, `6f7eb411d`, `3cbe6690b` | GATE 2's finished frames: from 0.6 to 2.7 times off the store's, the largest at 3 ms a frame |
| PARITY, features | index colors, layers of a loci, caps, export, helpers, levels counted and waited for | `4230da651`, `474b62b66`, `b2dd3519f`, `9c79d5384`, `29285dc83`, `40dd9ac0c` | images of both paths a setting at a time; reviews |
| OVERLAY, ALIKE | a level's fade by fragment in the target's own range; a density grid hiding only where its list is drawn | `6796ef22b`, `2e37ab81c` | images; tests failing without the fixes; reviews |
| The last gate | the full set; three files split; two tests on contexts of their own | `539972f79`, `c0b795f58` | WebGPU 138 files, visual on three profiles, quick, GL medium |

## Learned

- Finished frames are the measure; four other ways of timing gave wrong figures. Now `scripts/frame-times.mjs`, with a line of the
  instance.
- A fix can pass its tests and change nothing where the defect was seen. Now a line of the instance.
- The fold-back: merged, all six items the instance's (the author: "all but 4 which should decided in next slice").

## Left open

- `packages/graphics/TODO.md`: the page store, occlusion, geometry export, plugins on one context, tests.
- A worker's crash in about half of the full WebGPU runs, not reproduced in smaller ones; one WebGPU bloom picture wrong
  once. Both unexplained.
- Failing and not this work's: five quick tests by Windows paths, Seq\*'s host link story, `principles-ids` on Windows.
- Nothing is pushed. The next work is `slice-11`, levels of color.

## Self-check

Checked in the fold-back, on the claim that its proposals make the loop truer to what was built. Integrated: four lines and
two clauses of the instance's manifest. Carried: a kept script can be wrong for everyone at once, its count of frames its
guard.
