## Graphics

- [5.x] Fix a cartoon's strand next to a tubular helix: it ended beside the helix's axis, its arrow turned towards a
  fixed axis of the model
- [5.x] Fix a tubular helix of one residue at a chain's end (drawn as a flat disc)
- [5.x] Fix a cartoon through residues that lack backbone atoms: a helix or strand was cut there, its ribbon turned
  aside; it goes on in one piece
- [5.x] Fix the width of a chain's first residue in cartoon and putty with a size theme that varies along the chain
- [5.x] A chain of coarse elements (spheres, Gaussians) ends at its last element as an atomic one does, not a quarter of
  the way beyond, and one of a single element is drawn (a sphere)
- [5.x] A cartoon of coarse elements ends where some are left out (a selection), as an atomic one does, not drawn on
  across them
- [5.x] Fix tubular helices in a polymer, or a part of one, of fewer than four residues (not drawn)
- [5.x] Fix a cyclic polymer's cartoon and putty where a residue next to its closure is missing: drawn on to an atom of
  another chain, or not at all
- [5.x] Fix the bounding sphere of a cartoon and putty of a part of a chain, short of its ends (it could be clipped or
  culled too early)
- A cyclic polymer's cartoon and putty have no caps where it closes (a notch with round caps, a wall in a clipped or
  transparent one)

## Model

- [Breaking] `PolymerTraceIterator`'s elements have no `coarseBackboneFirst` and `coarseBackboneLast`
- Add `closedStart` and `closedEnd` to `PolymerTraceIterator`'s elements: whether a cyclic polymer's trace goes on to
  its other end, which the unit has too

### Migration

A custom visual that closes its segments where `coarseBackboneFirst` or `coarseBackboneLast` is set leaves that out: the
direction across the trace is now the same from both sides of such a residue, so there is no step to close. The trace
ends at `initial` and `final`, and at `first` without `closedStart` and `last` without `closedEnd`.
