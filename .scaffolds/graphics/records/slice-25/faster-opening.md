# slice-25: large packs open faster

## Asked

- "Faster pack opening"; "Yes, build it" (all four steps, as recommended).
- "What does closed-surface mean here?"; "Is this done on the gpu too?"; "Re Fixed: the insides of surfaces were often
  drawn unlit, on both backends - what does that mean?"
- "Will do sphere shader later"; of coarser surfaces without WebGPU: "Leave in todo".

## Decided

- Without WebGPU a list's cartoons are made at their coarsest at load, finer ones as a view nears, within
  `lodNearMemory`, as surfaces are. As recommended. `levels-of-detail.md` §6 and §9.
- By the stage that makes the CPU's surfaces (`representation-far.ts`), not as levels each a visual of its own, as the
  draft had it: those merge all their meshes again for each one made.
- Not an octahedron as a cartoon's stand-in: a surface's shape where a ribbon is due.
- A list's first layers are shown one before the others, with WebGPU too; for the first show alone.
- An image's limit counts from the last surface made, not from the start. `levels-of-detail.md` §5.

## Delivered

First picture / everything made, s, `master` (with slice-23) and now:

| Pack, backend | `master` | Now |
|---|---|---|
| `isg_mature`, WebGL2 | 11.1 / 11.1 | 0.5 to 0.7 / 1.5 |
| `MG_1184`, WebGL2 | 34 to 35 / 34 to 35 | 1.2 / 6.0 |
| Yeast slab, WebGPU | 5.2 to 5.7 / 5.9 to 6.7 | 3.8 / 6.2 |
| Whole yeast cell, WebGPU | 7.8 / 8.3 | 5.5 / 8.3 |

A jump into `MG_1184` without WebGPU: the longest block 20 to 23 s before, 0.7 now; all made after 30 to 35 s before,
24 now.

| What | Commits | Verified by |
|---|---|---|
| Whether an object draws both sides, a value of the object | `357a90670` | pictures at rest against `master`; a test on both backends |
| Surfaces in turns; a faster closed test and mesher; cartoons near alone; the surface first | `a2b8c6db0` | the same triangles by corner over 11,200 random tubes; exports of three packs, each copy once; two reviews |
| `master` merged twice, its cartoon shapes in this mesher | `2658c7418`, `4ad43eeb1` | the same comparison against its mesher; the times above |
| Five picture cases that say what they need, a level test without a race | `40fdc3d76` | the profile that failed; a delay that made the old test fail |

All tests, and the pictures of seven profiles, ran once at the end; the author looked at the packs on both backends.
After it two parts of the far stage's file moved to files of their own, the tests of particles run again.

## Cost

46 files outside the scaffold, 2,268 lines added and 627 deleted, the split of a file (166 of them moved) with them. Hours
were not counted.

## Learned

- The time of a load was not in what the load showed: 12 of 15 s were meshes that no whole view draws.
- Made only when near, they would have frozen the first close view for longer than before; the figures of a jump, taken
  before the design, showed it.
- Cut into turns, the work left states between them that other updates did not know of: most of what the reviews found.
- With WebGPU no part of a load is large; what could be gained was to show something sooner. A pack that opens in under
  2 s takes up to half a second longer for it.
- The fold-back: merged, its two rules (the author: "Yes").

## Left open

- `representation-far.ts` stays at 862 lines: what is wanted, made, drawn and let go is one state, whose parts would each
  need most of the others'.
- `isg_mature`'s largest molecules each block the page for 1.3 to 1.8 s, a surface in one go; two pipelines of the
  sphere raster take 1.3 to 1.5 s to compile (the author: later); without WebGPU large molecules have too fine a
  surface in a whole view, and look bumpy (the author: on the TODO). `packages/graphics/TODO.md` has these and what
  opening a slab is made of.
- Eight quick tests of the command menu (`packages/ui`) fail where three test runs share the machine, not alone: not
  looked into.
- Nothing is pushed.
