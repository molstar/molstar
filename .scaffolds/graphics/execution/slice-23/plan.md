# Plan: slice-23

Work id `slice-23`. **A cartoon drawn from its control points looks as the built mesh, wherever the trace has an end or
changes what it is of.** Asked by the author, after a cartoon drawn on the GPU had lines at a lower quality and tubular
helices that were too short, bent another way and closed by caps folded into them.

## What is known

- The rule is `packages/graphics/_spec/geometry.md`, section 5: the two look the same, whatever the options. It was
  held by the mean difference of whole images, which a residue out of place hardly moves.
- The first fix made tubular helices right and brought two regressions, which an independent review found: a chain's
  last residue beside a helix bent aside, and a helix cut to one residue by a selection read points of no chain.
- The review measured by residue. That is now the test, and the way to look at the cases it left open.

## The parts

| Part | Question |
|---|---|
| ENDS | the two regressions; a strand beside a tubular helix; a helix of one residue at a chain's end |
| CYCLIC | is a chain whose ends are bonded closed, with a helix across the closure and without? |
| SIZES | does the width follow a size theme that varies along the chain, next to a change of kind, a cap and an end? |
| COARSE | do units of spheres and Gaussians look as their mesh, their ends too? |
| BACKBONE | a helix split by residues that lack backbone atoms: its caps, its direction, its axis |

Each is measured first; what is within the sampling of the two surfaces (0.3 Angstrom at a size of 1) is closed as it is.

## Which side is changed

The mesh is the reference. Where the mesh itself is wrong, what both read (the trace iterator) is changed, so that they
stay the same, and the change is named to the author.

## Done when

- By residue the drawn trace is within 0.45 Angstrom of the mesh (vertices 0.2 to 0.3 apart) in every part above, or
  the difference stands in the spec with its reason.
- Each fix has a test that fails on the code before it.
- A trace without tubular helices reads no more texels a vertex than before.

## Out of scope

The trace's look itself; the ways the two blend a ribbon's direction (less than a pixel apart).
