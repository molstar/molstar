# Checklist: slice-23

- [x] The first fix: axis ends, bend, round caps, normals of coarse grids (`bebd9fd47`)
- [x] REVIEW of the first fix, independent: six findings, all of them held ([findings](findings.md))
- [x] ENDS: the two regressions, the strand beside a tubular helix, a helix of one residue at a chain's end
- [x] HOLD: the trace against the mesh by residue; the test that did not hold a coarse ribbon's lines named right
- [x] CYCLIC
- [x] SIZES
- [x] COARSE
- [x] BACKBONE
- [x] The spec, `mesh-auto-lod.md`, the comments, the changelog
- [x] REVIEW, independent, of all of it: ten findings, nine fixed and one left with its reason ([findings](findings.md))
- [x] CUTS: a chain cut by a unit goes on to the residue left out, as the mesh (decided by the author)
- [x] SPHERE: the bounding sphere holds a part of a chain, whatever its sizes
- [x] APP: the viewer on WebGPU, 1TUP: ribbons, round caps, lower quality, a chain in three parts, the mesh beside each
- [x] LOOK: the author ("Looks good on iPhone")
- [x] GATE: last (the author: "close the slice"); the figures are in the record
- [x] FINALIZE: what is open in the TODO; the fold-back; the record; `state.md`'s closing line
