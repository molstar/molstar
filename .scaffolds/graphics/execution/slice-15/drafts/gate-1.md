# Gate 1: figures and pictures

The committed code (marks once a layer, large surfaces in bricks) against the start of the slice. MB of 2^20 bytes on
the GPU, by `scripts/memory-use.mjs`; whole view, three layers.

| Pack | Off, start | Off, now (peak) | On, start | On, now (peak) |
| --- | --- | --- | --- | --- |
| `isg_mature` | 269 | 233 (268) | 325 | 242 (292) |
| `MG_1184` | 580 | 409 (466) | 1017 | 592 (738) |
| `yeast_slab_z600nm` | 1731 | 1199 (1272) | 3329 | 1983 (2293) |
| `yeast_cell_atoms` | 5197 | 2705 (2910) | 8978 | 3724 to 3831 (4130 to 4353) |

- The goal (under 3 GB off the store, under 4 GB on it) holds for the whole view. After a tour in and out the cell holds
  3232 off (peak 3527) and 4225 on it (peak 4721): what a tour made is kept.
- One layer alone holds what it did: off the store the same to 2 MB, on it less (spacefill of the slab 1297 to 1072).
  Layers removed one by one give their memory back: the slab off 1107, 852, 652, 76; on 1823, 1404, 1007, 76.

## Frame times

- At rest within 0.1 ms on `isg_mature` and `MG_1184`, both paths. The cell off the store: 14.7 to 14.9 ms close (+1.4
  %), 16.4 to 16.9 whole (+3.0 %, at the limit), three runs each. On the store it is faster than at the start.
- A moving camera off the store: the cell 168 / 109 / 251 ms a frame (in, pan, out) to 38 / 38 / 38, the slab 19 / 32 /
  18 to 18 / 28 / 16.
- The first pan over new ground on the store is heavier: the slab 41 to 46 ms a frame, now 52 to 58. No more is made:
  1002 surfaces over three pans before, 941 now, of them 83 % in the first before, 96 % now. Since the views' wants are
  read at every cull (review 10: a view at rest lacks nothing), what a pan wants comes in it, not in the next ones.
- After a jump on the store, as a user sees it (no wait called), the slab, six jumps, two runs: all it wants is made
  after 6.4 and 6.8 s before, 6.2 and 5.7 now, the same shapes (873, 868). `whenLevelsMade`, which images and exports
  wait for, takes longer: 18.0 and 17.9 s before, 20.5 and 21.6 now. Each shape that lands has every layer culled again
  (363 culls before, 916 now), as it may uncover a copy: what keeps none hidden at rest, so inherent.

## Pictures

As at the start but for pixels where copies meet, which vary by run. One view differs: the cell, whole, off the store,
after a close up (3687 pixels, 136 by more than 32). Now it equals the picture drawn with nothing hidden, pixel for
pixel; the start's lacked them. A frame after a scene's change has no levels to test against (`hiZ.clear`), draws all
and is final: before, another frame followed and hid by the occluder grid, which takes a crowd for solid
(`occluderOpticalDepth` 5: "sometimes a gap", its own description). With that at 10^6 no pixel is missing. So a redraw
of the same view still lacks these pixels, as before the slice: the setting's trade, not a fault of the culls. Tried:
the levels kept over a scene's change; the same memory and frame times, left out.

## What may still be saved on the store

| | Saves, the cell | Needs |
| --- | --- | --- |
| The lists' first rooms smaller | 340 to 470 of 1110 | nothing safe: tried, dropped |
| Rotations let go once composed | 240 to 350 | a second layout of a page |
| Tiles' last pages not held whole | 110 to 225 | pages of several tiles |

- The lists: a settled view uses at most 2.8 of 205 MB (`MG_1184`), 28 of 707 (the slab), 21 of 1111 (the cell). The
  rest is regions' first rooms, what views grew them to, and 96 MB a layer to spare.
- Built and dropped: `PagedRegionMinRoom` 512 to 64 and `PagedRegionInitialSlots` 2^23 to 2^21 (the cell 3640 to 3740,
  then 3268). The first rooms are not waste: with the spare they are what a frame that hides nothing is laid out in, and
  the cell needs 31.5 M slots for it. Its spacefill layer has 43.0 M, with the change 18.6 M. Seen: the first frame of a
  jump from close up out to the whole cell lacked copies (3577 pixels by more than 32, a dark patch); the committed code
  lacks none.
- Safe would be about 1.2 slots a copy (both phases, the first's slack): 38 M a layer, near what the spacefill layer has
  and more than the other two have (32.7 M). So there is nothing to win here for the cell.
- The first trial passed since its script had shown every view once before it took the first frames: rooms that views
  grew are kept. The review found it by arithmetic.
- The rotations and the last pages: left, the goal holds without them.

## Cold jumps, the committed code

A new page, the camera close before the layers are made, then out to the whole, in, out, and to 0.3 of the distance;
each first frame against the 25th after it. The cell and the slab on and off the store, `MG_1184` on it: no copy
missing. What differs is shapes made meanwhile (`MG_1184` 3753 pixels, as many emptied as filled), and off the
store the crowds' pixels above.

## The last gate

The committed code, one graphics run after another:

| Checks | Result |
| --- | --- |
| Quick tests | 25,450 pass; 13 fail, those known on Windows |
| WebGPU tests, every file | 1,102 pass, 12 skipped |
| Medium tests, the native GL backend | 1,938 pass |
| Picture suite, seven profiles | no failure (`webgpu` 489, `webgpu-core` 432, `webgl2` 484, `webgl1` 478) |
| Types, workspace, release, lint, file sizes | clean, but a lint error in an untracked file that is not the slice's |

## How it was measured (for the fold-back)

- Pictures are compared after the same views in the same order: a close up before it changes a view.
- No `timeout` around a run of Chrome: it kills the tree, which shows as a crashed target.
- A first frame is a first frame only on a new page: rooms, shapes and lists that earlier views grew hide what it lacks.
- How long shapes take after a jump is timed without `whenLevelsMade`, which has every layer culled as each lands.
- `scripts/frame-times.mjs` tells the mean of its frames; its header says the median.

## At the close

The committed code, `340f8df28`, with what was built after the gate. MB on the GPU, whole and at rest, three layers, and
the page's arrays:

| Pack | Off, start / now | On, start / now | Arrays, off / on, now |
| --- | --- | --- | --- |
| `isg_mature` | 269 / 233 | 325 / 236 | 93 / 101 |
| `MG_1184` | 580 / 409 | 1,017 / 564 | 191 / 227 |
| `yeast_slab_z600nm` | 1,731 / 1,195 | 3,329 / 1,795 | 719 / 937 |
| `yeast_cell_atoms` | 5,197 / 2,615 | 8,978 / 3,418 | 1,157 / 1,950 |

After a tour in and out the cell holds 3,142 off the store (peak 3,438) and 3,771 on it (peak 4,116).

Frames, ms, close / whole, two runs a build:

| Pack | Off, start | Off, now | On, start | On, now |
| --- | --- | --- | --- | --- |
| `yeast_cell_atoms` | 14.6 / 16.4 | 14.8 / 16.9 | 15.2 / 40.0 | 8.8 / 16.0 |
| `MG_1184` | 7.4 / 3.0 | 7.3 / 3.0 | 7.7 / 3.0 | 7.7 / 3.1 |
| `yeast_slab_z600nm` | 6.4 / 10.6 | 6.6 / 10.8 | 5.5 / 10.4 | 5.3 / 10.5 |

There the start's build always ran first off the store. The three nearest the limit again, four runs, each build as
often first (start / now): the cell off it, whole, 16.5 / 16.7 (+1.5 %); the slab off it, close, 6.3 / 6.4 (+2 %);
`MG_1184` on it, whole, 3.0 / 2.9.

The quick tests: the 13 known on Windows fail, 25,460 pass.
