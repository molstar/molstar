# slice-15: less memory for a list's layers

## Asked

- "Next slice should be about reducing memory, probably mostly gpu. Currently we use many multiples of the original full
  yeast pack size. Probably biggest issue is duplicated poses across representations."
- "There is a lot or re re re reviewing going. Is there a complexity issue?"; "Simplification first".
- "Do we have plans to reduce on store memory?"; "Then build shared store. The smaller off store saving".
- "Do an account of where the memory now goes"; "Do marks"; "Both together and refactor as needed to reduce complexity";
  "Look at the counts array".

## Decided

- The full yeast cell, whole, under 3 GB off the store and under 4 GB on it; no view more than 3 % slower; no setting;
  no copy missing for a frame (GATE 0, as recommended).
- Any two representations of a list share, on both paths: poses, values and members, the copies' cells.
  `particle-store.md` §1 and 5, `design/page-store.md`.
- What is made for a view is kept by the view's number, in place of a dozen comparisons. `canvas.md` §1.
- Left out: a packed pose, smaller first rooms for the lists of drawn copies (a frame lacked copies), the rotations as
  stored let go, the marked members' part alone; the text's glyphs, one texture for all (the author).

## Delivered

The full yeast cell with three layers, whole, at rest, MB on the GPU: off the store 5,197 to 2,615, on it 8,978 to 3,418
(runs vary by up to 140). A frame of any view within 2 % of the start's, or faster: the cell on the store, whole, 40 to
16 ms.

| What | Commits | Verified by |
|---|---|---|
| The store's room, idle textures let go | `1832223b1` | 9.0 to 7.6 GB on the store |
| Poses once off the store; one number for a view | `1832223b1` | 5.2 to 3.0 GB off it; 13 rounds of review of all that is built here, then one of the simplification |
| Values and poses once on the store | `f4c7c6868` | 7.6 to 4.3 GB; a review |
| The copies' cells once | `b1936948f` | 3.0 to 2.7 GB off the store; a review |
| Colors and marks once for a layer's objects | `96b729b9e` | 4.3 to 3.8 GB on the store; a review |
| Very large surfaces in bricks | `7c72626fa` | one surface 2.8 to 0.4 GB while made; a review |
| Marks as something is marked, off the store | `def8d096e` | 90 MB, and 87 in the page; a review |
| A page's members packed, once for the layers | `ca240f948` | 3.8 to 3.4 GB on the store, 330 MB in the page; a review |
| No array counting the copies | `340f8df28` | 171 and 120 MB in the page; a review |
| `scripts/memory-use.mjs` | `569a3510c`, `2ea69a85d` | every buffer by its label |

## Cost

173 files outside the scaffold, 14,047 lines added and 4,403 deleted; of them 97 of the packages' sources, 6,390 and
3,681. Hours were not counted.

## Learned

- Sharing the data was the small part: what may stand of a still view took 13 rounds, until one number replaced a dozen
  answers.
- What looked like waste was at times in use: the lists' first rooms hold the frame that hides nothing.
- An account of every buffer, taken again after the last gate, found what the plan had not named: 442 MB on the GPU on
  the store, 90 off it, and 250 to 450 in the page.
- The fold-back: merged, all three (the author: "Add all 3").

## Left open

- After a tour in and out the cell holds 3.1 GB off the store and 3.8 on it: what the tour made or grew is kept.
- `packages/graphics/TODO.md`: the page store, poses shared by a list's layers. WebGL's memory was not measured.
- Nothing is pushed.

## Self-check

Checked in the fold-back. Integrated: a clause of the instance's manifest replaced, two added to. Carried: no check
holds any of them.
