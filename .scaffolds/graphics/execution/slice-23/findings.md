# Findings: slice-23

The largest distance of a residue's surface from the mesh's, in Angstrom, at a size of 1.

| Found | Before | Now | Cause |
|---|---|---|---|
| A chain's last residue right after a tubular helix is bent aside | 1.06 | 0.20 | the last point has no segment after it: its own code was read as the next point's |
| A helix cut to its first or last residue by a selection: 70 of the 1035 ranges of crambin gave no numbers | - | none | such a point has a neighbor on one side at most, and the code read the other |
| A strand beside a tubular helix | 0.87 | 0.26 | the mesh: it went on from the strand's atom, so beside the axis, and turned towards a fixed axis of the world |
| A helix of one residue at a chain's first or last | 1.55 | 0.27 | the mesh: all of the residue's points were one |
| The image test of a coarse ribbon passes with its defect back | - | - | the two grids differ by more than the lines are wide, from 14 views |
| A cyclic chain is open at its closure, whatever is across | 1.95 | 0.23 | the frames ended each chain at the polymer's last residue; the mesh goes on |
| A cyclic helix with round caps has a notch at the closure | - | none | both: a cap at the polymer's first and last residue, cyclic or not |
| A size that changes across a cap (1.5 to 0.6) | 0.68 | 0.21 | the tube held the point's own size up to a cap, the mesh goes on to the neighbor's |
| The width of a chain's first residue under such a size | 0.75 | in bound | the mesh: its curve was moved to the half drawn, its widths not |
| A short ribbon helix turned the other way around (1tup, crambin with helices of 1 and 2) | 0.84 | 0.40 | the frame's tangent took a mean tension where the kind changes, the curve the standard one |
| A coarse chain's end | 3.18 | 0.08 | the mesh: the coarse iterator told of no end, so a quarter of the way beyond; one element alone was a line |
| A ribbon helix through residues of a CA alone | 0.78 | 0.25 | the mesh: a residue's direction depended on which neighbor asked, one lacking atoms took a stale one |

The second review, of all of the above (the distance now to the other surface's triangles, strands both ways):

| Found | Before | Now | Cause |
|---|---|---|---|
| A cyclic chain of which the unit has one end alone: the mesh and putty open there | open | capped | the change of the caps above took the model's closure for the unit's |
| A strand beside a tubular helix turned the other way around (15 of 2520 residues of random kinds) | 0.81 | 0.41 | the frame's tangent went by the atom beside the axis, the curve by the axis |
| A cyclic chain lacking a residue beside its closure | 2.7, no numbers | 0.45 | the iterator read on past the range of the other end's residues |
| The arrow of a strand that ends its chain, blunt in the tube | 0.69 | 0.03 | it tapered over a whole span, half of which is not drawn; the test left strands out |
| A coarse chain with elements left out, bridged in the mesh | 12 | in bound | the coarse iterator went by the unit's elements, not the model's |
| One residue of a tubular helix alone: a ball of 3 around | 3.0 | 0.4 | the sphere was by the helix's width |
| A tubular helix in a range of under four residues: no numbers | - | none | such a range has no axis |
| The bounding sphere, the mesh's, the tube's and putty's, short of a part of a chain: 1.0 by the default sizes (crambin, tubular helices), 2.0 of its trace atoms alone, 5.0 where sizes vary | 5.0 | 0 | by the unit's atoms and sizes: not the span beyond a cut, the size across it, nor a tubular helix's axis. First seen in rings alone, where it had been looked for |
| Where a unit cuts a chain the tube ended at its last point, the mesh halfway to the residue left out: two parts shown apart had a gap of a residue | 2.0 | 0.45 | the frames had the unit's points alone; now the chain's next two beyond a cut, held |

By 60 random secondary structures of crambin (ribbon, tubular, round caps) no residue is over 0.42; with sizes from 0.2 to
1.2 one residue of 40 such structures is over 0.45, at 0.48. Of 816 surfaces of random cuts
of crambin and of gapped rings none is over 0.5; of as many without strands (the mesh is open before an arrow) none is
without numbers, each open at the residues the mesh is.

Left as they are:

- **A size of exactly 0 beside a cap**: the tube draws nothing up to the cap, the mesh goes on to half the neighbor's
  size. No size theme gives 0 to a residue unless told to.

Units of Gaussians have no size by the physical theme: neither draws anything, as before.

What is left is the sampling of the two: 0.2 to 0.3 at a size of 1, more in proportion to a larger one.
