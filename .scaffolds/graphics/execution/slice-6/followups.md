# Followups: slice-6

Parked before Gate 0: concerns and targets, none built, none measured. The reasoning is in the plan's dated lines and
[drafts/unstated-rules.md](drafts/unstated-rules.md).

## Concerns

- **An object's transform carries two things on a page store**: `uObjectTransform` is the transient transform, and on
  a store the representation's transform before it (`objectPlacement` says which part). What follows: the drawn bounds
  by an inversion; no occluder grid for a store so transformed (it primes no depth pyramid); the radii by the
  transform's x axis; a CPU cull grid that would be moved by both.
- **The data's unit is drawn as an object's transform.** A list in another unit than the canvas's is a constant of the
  data; as an object's transform it makes every store of such data a transformed one, with the concern above.
- **Poses changed have no fast path.** A page store's posed page is let go and added again whole; an unpaged object's
  instance grid and its cull's cells are built again on the CPU. Every cull structure is spatial (page boxes, cells,
  the instance grid, the occluder grid) and none is refitted or padded for motion.
- **A store's marked count is kept by hand** at each writer of its markers, and read through an untyped value and a
  cast; a writer that forgets leaves it wrong silently, and it decides whether the markers are read.
- **A store's update decides inline**: eight booleans and their combinations choose between a reset and a write; a
  prop read by the cull alone is left out of the comparison by name.
- **The boundary helper's `'ritter'` mode**: its sphere depends on the points' order. Read, not tested: its include
  pass keeps the same extremes on the three axes as the other modes keep on their directions (the six-direction
  mode's without the dot products), so the helper's kept sphere extents (`getSphereExtents`, `includeExtents`) hold
  in it; whether its sphere carries extrema is not read. No test of the two together.
- **A pick's and a loci's bounds on a transformed store**: not known to be the world's.

## Targets

- The data's unit handled apart from an object's transform: a scale of the list read where its poses are composed, or
  of the canvas's world; the author's call, model's or the canvas's API.
- An object's own transform by one uniform (its fast path), with its parts named, its bounds without an inversion and
  its occluder grid kept.
- A fast path for changed poses, designed from a measurement: poses changed every frame on a page store and on an
  unpaged object, at a share of the pages and at all, CPU and GPU time apart.
- A marker layer that counts its own writes, a typed entry to `Visual.mark`, a debug recount.
- A store's reset-or-write decision as one function of values, tested a row a rule, its rows the sequences a store's
  user relies on (a member's level moved, an id room reserved and grown, a page laid again from the same rows, a group
  of another opacity).
- The store's state by owner (members, copies, marks): after the store's users have taken it as merged.
- A store a geometry kind as a parameter of its creation: with targets other than spheres drawn by pages.
