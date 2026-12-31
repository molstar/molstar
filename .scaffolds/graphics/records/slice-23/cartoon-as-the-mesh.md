# slice-23: a cartoon from control points as the built mesh

## Asked

1. "gpu lower quality has artefacts"; "gpu tubular helices are too short and round caps are overlapping and tube bend
   considerably differrently", with pictures of 1tqn.
2. "independent review", then "Everything".
3. "lets make this a slice and also look into cyclic chains with a helix across the closure [...], size themes that vary
   along the chain, coarse units, and helices split by missing backbone atoms".
4. "Meet as meshes do": two parts of a chain shown apart.
5. "handle the open bounding sphere issue".
6. "Looks good on iPhone"; "close the slice".

## Decided

- The mesh is the reference; where it is wrong itself, what both read is changed, so that they stay the same.
- A part of a chain goes on halfway to the residue left out and is open there, as the mesh: the author. A trace stored
  without its structure ends closed at its last point. `packages/graphics/_spec/geometry.md`, section 5.
- `coarseBackboneFirst` and `coarseBackboneLast` of the trace iterator's elements are gone, a break of its API with a
  migration note.

## Delivered

The largest distance of a residue's surface from the mesh's, in Angstrom, at a size of 1; vertices are 0.2 to 0.3 apart.

| What | Before | Now | Commits |
|---|---|---|---|
| Tubular helices, round caps, coarse ribbons | - | - | `bebd9fd47` |
| A chain's end beside a tubular helix; a strand beside one | 1.06, 0.87 | 0.20, 0.26 | `37fb82f37` |
| Cyclic chains | 1.95 | 0.23 | `37fb82f37` |
| A size that changes across a cap | 0.68 | 0.21 | `37fb82f37` |
| A coarse chain's end | 3.18 | 0.08 | `37fb82f37` |
| A helix through residues of a CA alone | 0.78 | 0.25 | `37fb82f37` |
| Two parts of a chain shown apart: the gap | 2.0 | 0.45 | `37fb82f37` |
| The bounding sphere, short of a part of a chain (the mesh's and putty's too) | 5.0 | 0 | `c055625fc` |

Verified by the distance both ways on random secondary structures, cuts and rings, each fix by a test that fails on the
code before it; 104,496 surfaces inside their spheres; the viewer on WebGPU with 1tup, the mesh beside each; the
author's look on a phone.

The last gate, on `c055625fc`: types, lint and the workspace's checks; the quick, medium and heavy lanes of the whole
workspace, every Dawn file, the native GL files of the canvas, and the 47 visual cases of particles, tiles and glow
(those that draw a cartoon among them) on WebGL2 and WebGPU. What fails: 14 quick tests and 2 heavy time bounds, all
known to fail on Windows whatever the change. Five more heavy tests failed beside other work on the machine and pass
without it.

## Cost

23 files outside the scaffold, 1,869 lines added and 457 deleted, 919 of the added ones tests. Two reviews, no lanes.
Hours were not counted. The bounding sphere's change costs the mesh, the tube and putty no time that could be told apart;
the rest was not timed.

## Learned

- A mean over an image, and the shader against its own copy, hid every one of these; the distance by residue shows them.
- A fix of what two paths share is a change of the other path too: the slice's own regression was in the mesh and putty.
- The bounding sphere was first reported short on made-up rings alone, where it had been looked for alone.
- The fold-back proposed nothing.

## Left open

- A residue of size 0 beside a cap; cyclic chains are held by made-up rings alone. Both in `packages/graphics/TODO.md`.
- 1tqn, on which it was reported, was not compared with the mesh here.
- `slice-25` rewrites how the tube's mesh is made, from the code before this work: whoever lands second compares the two
  by `polymer-trace-parity.test.ts`.
- Nothing is pushed, nothing has run in CI.
