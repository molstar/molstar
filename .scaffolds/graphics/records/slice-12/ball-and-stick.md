# slice-12: ball & stick targets

## Asked

- Ball & stick for particle targets, on and off the page store.
- "Sticks (cylinders) need to be shown for longer (maybe thicker). We don't want a loose soup of spheres."; "How far
  sticks stay should be a param".
- "Also need to think of making bond calc less blocking"; then the bonds in the pack, unpacked on upload: "Also ok if this
  is webgpu only. No need to force it onto webgl1/2".
- "Goal is the drastically reduce number of draw calls for perf"; "Do quad".
- "on full yeast something is still making it slow"; "look into tubes matrix saving and other similar savings".
- The testbed's action with ball & stick near and a cartoon from 300 Å.

## Decided

- Bonds by distance, a target at a time, where a pack has none (GATE 0, as recommended); then packed bonds in the packs,
  about 1.5 bytes a bond, unpacked by a kernel on WebGPU alone (the author). `model/_spec/formats.md`,
  `levels-of-detail.md` §8.
- One cull on the store, the sticks a companion of the balls; off it two objects. `particle-store.md` §2.
- Sticks to `sticksUntil`, 1.15 Å a pixel, at least two pixels wide, then spacefill's levels; not fewer, grown balls (the
  author, by the look). `levels-of-detail.md` §8.
- Cylinders are quads, for every cylinder and backend (the author). `geometry.md` §6.
- Still no sharing between representations: a copy's poses once a layer.
- Lipids go from sticks to solid spheres at 300 Å ("Keep as is").

## Delivered

| Step | What | Commits | Verified by |
|---|---|---|---|
| BALLS, STICKS, STORE | the type, its levels, the companion, sticks on demand | `b8ce152ea` | images on and off the store; three reviews; the author on a phone (the half bonds' colors too) and in Chrome |
| Making sticks | the balls' tables shared, in turns | `29ceb82ed` | no long task; the longest frame gap 208 to 74 ms |
| Packed bonds | in the packs, unpacked on the GPU | `67369e95c` | `yeast_atoms_3x3x3`'s sticks in 0.6 s where 1.6; pictures alike; a review |
| Quads | cylinder impostors | `d220b11bf` | 23 to 30 % less a frame; new cases against the box on three backends; a review |
| The full cell | stalls, memory, a membrane's color | `49e54d703` | six places blocked 1 s in all where 10; 5.5 GB on the GPU where 7.5; three reviews |
| The last gate | two glow defects, three files split, six cases of reduced profiles | `d68a03e5a`, `4081d21e0`, `9819b4aff` | every quick, medium and WebGPU file again at the end (eight quick tests fail on Windows alone); the visual suite on seven profiles; a review |

## Cost

127 files outside the scaffold, 6,119 lines added and 774 deleted. Hours were not counted.

## Learned

- Balls grown for fewer sticks measured well and looked wrong: the author's look decided the levels.
- Tests drew one target of atoms on WebGPU: two targets, a bead and WebGL each showed a defect no test had.
- What blocks a page and fills a card shows in the largest pack alone.
- A failure from run to run was called a one-off twice; it was a defect, older than this work.
- Every round of review found a defect in the fixes of the round before.
- The fold-back: merged, all four items (the author: "All four and keep it").

## Left open

- `packages/graphics/TODO.md`: ball & stick and cylinders, the page store, levels of detail.
- WebXR not looked at in a headset.
- The testbed's action stays, what a pack opens with, until a preset takes its place (the author).
- Nothing is pushed. The next work is `slice-14`, levels for structures' ball & stick.

## Self-check

Checked in the fold-back, on the claim that its proposals make the loop truer to what was built. Integrated: four clauses
of the instance's manifest. Carried: no check holds any of them.
