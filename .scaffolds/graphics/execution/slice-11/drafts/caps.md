# CAPS: the diagnosis

`scripts/frame-times.mjs --effects gaussian-surface --caps off,on`, 1200x800, ms a finished frame. "In view": a trial
build whose caps leave out copies out of the frustum for every target.

| Pack, view | Store | Caps off | Caps on | On, in view | CPU of a frame: off, on, in view |
|---|---|---|---|---|---|
| `yeast_atoms_3x3x3`, close (two runs) | off | 3.1–3.5 | 17.9–18.0 | 3.6 | 0.8, 4.3, 3.3 |
| `yeast_atoms_3x3x3`, close (two runs) | on | 1.8–1.9 | 3.2 | – | 1.6, 1.6, – |
| `yeast_cell_atoms`, close (one run) | off | 6.3 | 29.7 | 24.9 | 1.0, 29.3, 24.7 |
| `yeast_cell_atoms`, close (one run) | on | 3.5 | 6.4 | the same | 2.0, 2.1, 2.1 |
| `yeast_cell_atoms`, whole (one run) | off | 11.4 | 11.3 | 11.4 | 0.8, 1.7, 1.6 |
| `yeast_cell_atoms`, whole (one run) | on | 10.8 | 19.1 | the same | 1.5, 1.6, 1.6 |

## Causes

1. **Copies out of view are drawn, off the store** (the GPU's part, all of the small pack's): `cutSegment` tests the
   frustum only for members of more than `CutInViewInstances` (1024) copies; of the others it draws every copy the
   endless near plane cuts, across the whole pack, each at a fine level. 4983 replayed draws to 13 with the test. Its
   reason (the cut set stays while the view turns, so recordings replay) holds for a few copies, not for many targets
   of a few copies each.
2. **Every target's copies are looked at each frame, off the store** (the CPU's part, most of the full cell's):
   profiled in the in-view build, `cutSegment` is 20 of 27 ms a frame. Close up the near plane is 1 Å off the eye: what
   can be cut lies around that small window, but copies are found by the endless plane first.
3. **One block of 2.9 s** the first time the full cell is seen close with caps, off the store; none without caps. Taken
   from the code, not profiled: every target's copies' spheres, factors and grids are made at once (`getCutSpheres`,
   `getCutSpreads`, `getMemberGrid`).
4. **On the store every copy drawn is marked and filled** where near cuts the store's sphere: 3 ms close, 8 to 9 ms in the
   full cell's whole view, where near lies about 1000 Å behind the front of the visible bounds. Whether any copy is cut
   there: not checked.

Of cause 3, profiled since: a full cell has 31 million particles; their spheres, factors and grids made and looked
through at once.

## The fix

The proposal was to look for the cut copies better on the CPU. Dropped: the data of every copy would still be made
there. Instead an object the GPU culls draws its caps of all the copies its cull draws, as on the store
(`Renderable.renderSegments` undefined then), and only where a target's sphere is cut. An object culled on the CPU draws
the copies cut, and from 1024 instances of the whole object (before: of one target) those in view alone.

| Pack, view (off the store) | Caps off | Caps on, before | Caps on, now | CPU, before and now |
|---|---|---|---|---|
| `yeast_atoms_3x3x3`, close (two runs) | 3.2 | 17.9–18.0 | 5.1 | 4.3, 1.1 |
| `yeast_cell_atoms`, close (one run) | 6.3 | 29.7 | 10.5 | 29.3, 1.5 |
| `yeast_cell_atoms`, whole (one run) | 11.4 | 11.3 | 11.3 | 1.7, 2.0 |
| `yeast_atoms_3x3x3`, a clip plane, close (one run) | 3.3 | 9.3 | 5.5 | 10.4, 1.2 |
| `yeast_atoms_3x3x3`, a clip plane, whole (one run) | 1.3–1.4 | 7.6 | 1.7 | 8.5, 1.3 |

- The block of 2.9 s is gone (none over 100 ms as the close view is reached).
- What caps add close up, the small pack and the full cell: 1.9 and 4.2 ms off the store, 1.3 and 2.9 on it: the copies
  in view drawn again to mark and to fill. Why off the store is dearer: not looked into.
- Tried and dropped: copies the near plane does not reach dropped in the vertex stage, 0.2 ms.
- Pictures with a clip plane's caps in view: 0.011% of pixels differ visibly before and after, none on the store.
- The store's caps in the whole view (cause 4): next.

## The review

Three defects of the first version, each fixed and with a test that fails without it:

- The caps of a small object recorded again each frame as the view turned: the test for the view was made for every
  target, not from a count (`webgpu-draw-lists.test.ts`, there before).
- The caps of marked copies stale as the camera moved: drawn of the marked lists, their version still the visible
  lists' (`webgpu-cap-draws.test.ts`).
- A throw where a view was drawn without the GPU's cull and an object changed: the cull's mode switched between the
  caps chosen and drawn (the same file).

## On the store

In a whole view of either pack no page's box is cut by near. Of the full cell's 5639 pages the nearest box is 1178 Å
behind near, the largest reach 803 Å; of its 8460 members' spheres (of the box of their pages) 4029 cross near (at the
camera of a run of the store alone). So the pages' boxes are asked (`cutsPages`), a fraction of a millisecond, before
any copy is marked.

`yeast_cell_atoms`, both builds in one run, one run each:

| View, camera | Caps off | Caps on, before | Caps on, now |
|---|---|---|---|
| Whole, 1065.5,655.6,-915.2,33095.7 | 10.7 | 18.3 | 10.7 |
| Whole, -789.6,-20.2,137.3,25378.2 | 10.3 | 10.4 | 10.4 |
| Close, -789.6,-20.2,137.3,25378.2 | 3.3 | 5.8 | 5.8 |

- The camera decides whether near cuts the object's sphere: a run of `--stores on` alone takes the store's bounds, near
  before all of it, and shows no gain. Compare at one `--camera`.
- Pictures before and after: the same, or 0.075% of pixels by a rounding (close, none visibly).
- Close up near cuts pages, and every copy in view is drawn again to mark and to fill, as off the store: what is left,
  inherent to both.

The review of it found two caps lost, both fixed, each with a test that fails without it
(`webgpu-particle-store-parity.test.ts`): in the frames of an update that moves pages (the records read live, ahead of
the GPU: now the boxes last synced), and with the levels frozen (`freezeLevels`: near tested by the frozen plane, now by
the camera's own). Left, both from before: XR eyes turned against each other are culled by one plane, and a cap only
the second eye's near cuts can be missed; a Simularium list's box is its simulation's, a particle out of it not culled
nor capped rightly. Read, not reproduced.

## The gap left close up

Full cell, Gaussian surface, close, one camera (1065.5,655.6,-915.2,33095.7), ms a finished frame:

| | Off the store | On the store |
|---|---|---|
| Caps off | 6.3 | 3.5 |
| Caps on | 10.4 | 6.4 |
| Caps on, their viewport 1/16 (no pixels to speak of) | 9.6 | 5.8 |
| Caps' indexed draws alone | 8.9 | 5.3 |
| Caps' class draws alone | 8.3 | 5.0 |
| Draw calls, replayed ones too: caps off, on | 1120, 3276 | 1268, 3720 |
| Triangles of a pass over the copies | 9.2 M | 8.9 M |

- Caps are two more passes over every copy drawn (mark, fill): twice the surface's draw calls, 2156 and 2452, all
  indirect, about 86% of them empty (a level or class without copies in view).
- The gap is the vertices': 3.3 against 2.3 ms with no pixels, in the indexed and the class draws alike, for about the
  same triangles. Not the caps' own: the surface's own draw costs more off the store as well.
- Not the level range tested again a vertex (`cull_level_instance_wgsl`): without it (a trial build) the same times.
  What makes the vertices dearer off the store is not found.

**The empty draws cost nothing.** The same frames with every empty indirect draw left out (of the pass and of its
bundles), alternating in one page, the pictures the same, ms a finished frame:

| | Indirect draws, empty of them | As they are | Without the empty |
|---|---|---|---|
| Off the store, caps on | 3234, 2790 | 10.5 | 10.5 |
| On the store, caps on | 3678, 3201 | 6.4 | 6.4 |
| Off the store, caps off | 1078, 930 | 6.3 | 6.3 |
| On the store, caps off | 1226, 1064 | 3.6 | 3.5 |

They do cost CPU, most of it in the browser's GPU process, beside the page's thread (300 frames each, twice; ms a frame):

| | GPU process, as they are | Without the empty | Page: all its script | Page: every indirect draw |
|---|---|---|---|---|
| Off the store, caps on | 1.7 | 1.2 | 1.4 | 0.13 |
| On the store, caps on | 2.0 | 1.55 | 2.0 | 0.11 |
| Off the store, caps off | 1.0 | 0.9 | 0.7 | 0.04 |
| On the store, caps off | 1.5 | 1.35 | 2.0 | 0.05 |

About 0.5 ms with caps there, 0.1 at most in the page: under the GPU's 6 to 10 ms a frame, so no frame is later for it.

A first version of the trial showed 1.5 ms gained: it kept references to offset arrays the renderer reuses, so the
caps' draws had wrong data and the cap was gone, without a WebGPU error. A trial that changes what is drawn is
believed only with its picture compared in the same run. In this view the camera is inside a surface, its cap over the
whole picture.
