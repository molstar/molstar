# Models

`Model` (`src/model/structure/model/model.ts`): one model of a file, read-only. Atoms are the integers `[0, atomCount)`
(`ElementIndex`).

## 1. Fields

| Field                                         | What                                                                                               |
| --------------------------------------------- | -------------------------------------------------------------------------------------------------- |
| `id`, `entryId`, `label`, `entry`, `modelNum` | identity; `modelNum` is the file's model number, or the frame index for frames from coordinates    |
| `modelNumInFile`                              | of a frame from coordinates: the number in its file of the model it moves (`Model.getNumInFile`)   |
| `sourceData: ModelFormat`                     | the parsed file (`kind` names the format, formats.md §1)                                           |
| `atomicHierarchy`, `atomicConformation`       | who and where: §2                                                                                  |
| `atomicRanges`                                | `polymerRanges`, `gapRanges` (atom ranges), `cyclicPolymerMap`                                     |
| `atomicChainOperatorMappinng`                 | chain → operator for models written with operators applied (sic, the name is in use)               |
| `coarseHierarchy`, `coarseConformation`       | spheres and gaussians of integrative models                                                        |
| `entities`, `sequence`, `properties`          | entity table and subtypes; sequences per entity; missing residues, component maps, `structAsymMap` |
| `customProperties`                            | descriptors, reference counts and assets of attached properties (properties.md §1)                 |
| `_staticPropertyData`, `_dynamicPropertyData` | property bags: §3                                                                                  |
| `parent`                                      | `Model.getRoot(m) = m.parent ?? m`; nothing in the repository sets it                              |

## 2. Hierarchy and conformation

- **Hierarchy** (`properties/atomic/hierarchy.ts`): `atoms`, `residues`, `chains` tables; `residueAtomSegments` and
  `chainAtomSegments` (offsets plus a per-atom index); `index` (lookups by label/auth ids, -1 when absent); `derived`
  (atomic numbers; per residue the trace, direction atoms, molecule and polymer type).
- **Sorting**: atoms are sorted by entity, asym and seq id within chains that have `label_seq_id`, so residues and
  chains are contiguous. `atomSourceIndex` (absolute rows of the file's `atom_site`) and `residueSourceIndex` map back;
  export reads through them.
- **Rows of a model**: `Model.getAtomRows` numbers a model's atoms by their rows among its own, from 0, and
  `Model.getInvertedAtomSourceIndex` gives the atom at each. What is given per atom beside the file is by them: a
  frame's coordinates, `IndexPairBonds`; a reader puts other values in the model's order (`Model.orderByAtoms`: charges,
  velocities). Why: by absolute rows, a second model whose atoms differ from the first's had no positions and no listed
  bonds, and one with the same atoms has the first's `atomSourceIndex`, with its hierarchy. A place in the hierarchy is
  a third number: the same only where nothing was sorted. So a row has a type of its own (`AtomRow`): the compiler
  refuses to pass or assign one as an `ElementIndex`, or the other way round, but takes either as the index of an array
  or a column.
- **Segments**: a chain starts when entity or `label_asym_id` changes; a residue when seq id, auth seq id or insertion
  code changes, not the component, so microheterogeneity stays one residue.
- **Conformation** (`properties/atomic/conformation.ts`): `id`, `atomId`, `occupancy`, `B_iso_or_equiv`, `x/y/z`.
  `atomId` lives here because mmCIF gives corresponding atoms different ids in different models. Read positions through
  a unit's `conformation` (it applies the operator), not from `x/y/z`.
- **Coarse**: `spheres` and `gaussians` (`CoarseElements`: entity, asym, seq ranges, chain segments, polymer and gap
  ranges) with their own conformation and a lazy `CoarseIndex`.
- **Ranges** (`utils/atomic-ranges.ts`): a gap where seq ids jump or backbone atoms are more than 3 Å apart (10 Å
  coarse); computed from the first frame and shared by later ones.

## 3. Frames and what they share

A frame is `{ ...model, id, modelNum, atomicConformation, _dynamicPropertyData: fresh }`: from coordinates
(`Model.trajectoryFromModelAndCoordinates`, `trajectoryFromTopologyAndCoordinates`) and from the next model of a file
whose atom, residue and chain tables equal the previous one's, its atoms at the same rows (`createModels`: with the
hierarchy it has the rows, and a frame's coordinates go by them).

| Shared by frames                                                                                 | Per frame                                              |
| ------------------------------------------------------------------------------------------------ | ------------------------------------------------------ |
| hierarchies, ranges, entities, sequence, `properties`, `customProperties`, `_staticPropertyData` | `id`, `modelNum`, conformation, `_dynamicPropertyData` |

- **Static data** does not depend on coordinates; **dynamic data** does. What a file says of one of its models is
  neither: the models of a topology differ in it, the frames that move one share it. It is in a bag of the static data
  by the model's number in the file (`per-model`, properties.md §1). Read a file's rows of a model by
  `Model.getNumInFile`, not `modelNum`: a frame's is its index, and can be another model's number. Neither bag is read
  directly: providers and `Model.*` helpers own their keys (`__AtomicRadii__`, `__Center__`, `TrajectoryInfo`,
  `CoordinatesHistory`, ...).
- `Model.areHierarchiesEqual` is identity of the hierarchies: shared topology.
- A frame must have the model's atom count (throws otherwise); frames in file order are reordered by
  `Model.getAtomRows`, in place on first use (`Coordinates.getAtomicConformation`).
- `Model.CoordinatesHistory` (static, on the root model) answers whether two models have equal coordinates for a set of
  elements; `Unit.isSameConformation` asks it before comparing coordinates.

## 4. Trajectories, coordinates, topologies

- `Trajectory`: `frameCount`, `duration`, `representative`, `getFrameAtIndex(i)` (a model or a task). `ArrayTrajectory`
  holds models. A frame may have other atoms than the one before: the engine then makes the structure again instead of
  remapping it. A LAMMPS dump opened on its own does (a group whose members change): consecutive frames with the same
  ids share a topology, any other frame has its own; as the coordinates of a topology such a dump is an error, not
  coordinates on the wrong atoms.
- `Coordinates` (`coordinates/coordinates.ts`): frames of `x/y/z` with optional cell, velocities, forces and a time:
  each frame's own from the file, never rebuilt from the first interval (runs pause, are joined, change stride), in `ps`
  (DCD, XTC, TRR, NetCDF) or, where the file has no time, in `step` (LAMMPS dumps); `step` when the file says which
  simulation step a frame is (DCD, LAMMPS dumps), to match box files by; a frame's model has both (`Model.FrameTime`,
  dynamic). Velocities (Å/ps) and forces (kcal/mol/Å) are kept whenever the file has them (TRR, NetCDF, LAMMPS dumps, in
  the units the dump states, else those asked for; GRO's velocities), on the frame's model too (`Model.Velocities`,
  `Model.Forces`, dynamic, in the model's order of atoms, made when first asked): behind an option they would be missing
  without a message. `coordinatesWithXsc` (`formats/structure/namd-xsc.ts`) gives frames a NAMD `.xsc`/`.xst` file's
  boxes, the last entry at or before their step, the corner the file's center less half of a + b + c.
- `Topology` (`topology/topology.ts`): `BasicData` plus bonds as index pairs; combined with coordinates into a
  trajectory whose frames share one `IndexPairBonds`, limited by the elements' distances, or for a coarse-grained model
  (`Model.isCoarseGrained`) by 10 Å: beads are bonded further apart than atoms, and a limit keeps the bonds of a
  molecule split by the box from being drawn across it.
- **Periodic frames** (`model/periodic.ts`): `Model.PeriodicBox` (dynamic) is a frame's simulation box, set only by
  readers of simulation output (frames from coordinates with a cell or a `Frame.box`, GRO, LAMMPS); a crystal's cell
  (`ModelSymmetry`) is never one, so no crystal or NMR model is moved. `ModelPeriodicity.makeWhole(frame)` moves each
  atom by a lattice vector next to its parent in a plan built once per topology (a BFS forest over `IndexPairBonds`,
  else over the hierarchy's hops, the atom before in a residue and the previous polymer residue in a chain, joined
  across the molecules it leaves apart by distance links: element pairing thresholds under the minimum image, found with
  a cell list that wraps at the box's faces, never to water, ions or metals; `planFromHierarchyAndDistances`). The whole
  frame is `Model.withAtomicConformation`: new coordinates, the ranges found again on whole coordinates (shared by the
  topology's whole frames), the reader's dynamic data without `__Center__`; one model per recent source frame and mode
  (an LRU per topology, held weakly by its hierarchy: caching every frame would hold a trajectory twice, and a
  module-level LRU would hold a dropped one; 2 to 16 source frames by a budget of atoms over every mode's made frame,
  400,000 by default, `ModelPeriodicity.setFrameBudget`: a count of frames alone grew with the system's size).
  `apply(frame, { kind: 'box', center? })` then moves each whole molecule by a lattice vector so its center is in the
  box (at the box's origin); with `center` atoms, their molecules are kept together, everything is translated so their
  mean is at the box's center, and every other molecule is moved into the box around them.
  `applyNoJump(trajectory, index)` keeps each molecule's center from moving a box length between frames of the same
  atoms: shifts in box vectors walked from the last frame asked or a checkpoint every 64 frames (sequential by nature).
  A frame whose file gives unwrapped coordinates beside the wrapped ones (`Frame.unwrapped`: LAMMPS image flags) has
  `Model.UnwrappedConformation` (made when first asked): whole moves each molecule's unwrapped coordinates so its root
  is where the frame has it, and no jump is frame 0's shifts on them, no walk; the frame itself stays as read.
  `Unit.remapModel` drops polymer and gap elements when the ranges differ.

## 5. Other models

- **Volume** (`model/volume/`): a `Grid` (`Tensor` cells, a spacegroup or matrix transform, stats, periodicity) and
  instances (transforms). Iso values absolute or relative (σ). Property bags `_propertyData` and `_localPropertyData`
  (caches on `volume.parent ?? volume`).
- **ParticleList** (`model/particles/`): packed coordinates (float32 or on a grid, `Positions`: loops over all branch on
  the kind once, the others read `GridPositions.get`), optional rotations (unit float32 or snorm16 quaternions,
  `ParticleRotations`: readers rotate by `2 / |q|²`, no decoded copy), radii, fibers and attributes; targets (a
  structure, shape, volume or template per particle); lazily derived transforms and target groups. Made by hand by
  `Particle.create` (of coordinates and what is wanted of the rest; lengths and target ids checked), never by filling
  the fields: its caches (`_propertyData`) are a list's own.
- **Particle tiles** (`model/particles/particle-tiles.ts`): a list subdivided on a regular grid, a particle in the tile
  of its center; a light catalog of what the tiles share known up front (a target's kind and what decides its programs,
  the targets' info, entities, compartments), the tiles' particles and the targets' data served on demand (sync or a
  task), a target one object for all tiles so whatever is keyed by it is one. A tile's frames the same particles posed
  otherwise (`Particle.withPoses`); a particle's key its index in the whole (its tile's base). Memory is the app's to
  measure: the model gives counts and byte estimates. The loader (`particle-tile-loader.ts`): the tiles wanted by
  priority, a few at once, a load no longer wanted cancelled, a tile's targets loaded once for all tiles; what is ready
  kept until released (letting go is the app's). The visibility (`particle-tile-visibility.ts`): the tiles a camera
  would see something of (in view by their reach, the box grown by their targets' radius; not sub-pixel; not hidden
  behind the tiles in front: their optical depth gathered front to back along a small grid of the camera's rays on the
  CPU, a ray opaque at 3 by default, from the back of what made it so). The opacities (`particle-tile-opaque.ts`): per
  block of a tile's cell the optical depth a length of its content, by its density (molecules of volume fraction φ and
  mean chord ℓ pass a line of length L with probability exp(-φL/ℓ); a molecule a solid sphere of its volume, its
  mass's). A heuristic (densities a mean, gaps finer than the rays not seen), erring towards keeping. The view
  (`particle-tile-view.ts`): one list of some ready tiles at a frame, by target (a target one run), a particle's key its
  index in the whole (kept across views of other tiles), per target its composition (its tiles and their ranges: which
  targets' instances another view changes); a frame step the previous view's particles posed otherwise
  (`Particle.withPoses`).
- **Slot lists** (`model/particles/particle-slots.ts`): `ParticleList.pages` set, a particle's index its slot (kept
  while it lives), `count` the slots, a page a slot range with a flat list of its own, the slots no page holds gaps; its
  own per-particle fields empty (read its pages: `ParticleSlots.forEachPage`); a version's changes from the one before
  (`pagesFrom`, classed once here so every consumer reads the same: a page replaced at its start by one of the same
  particles posed otherwise `posed`, whatever its targets; by its particles where they were with other targets alone,
  `Particle.withTargets`, `retargeted`, its slots and poses the same (what a consumer derived from its targets its own
  to check); any other added and removed; by identity, no pass over particles; the earlier version known by its pages
  object, not its list: a list holds its own `pagesFrom`, a chain keeping every version and removed page). A flat list
  (no pages) as it is; a consumer that does not read pages takes `ParticleSlots.flatten`. A tile set's slot view
  (`ParticleTileView.createSlots`): a tile's list its page at its base, a particle's slot its key; a tile added or let
  go a page.
- **Nested lists** (`model/particles/particle-nesting.ts`; not reached from `particle-list.ts`, which every loci names:
  the module gives the list its code as it loads, `Particle.provideNesting`, and a templated or deferred list without it
  throws, so what makes one imports it): a target of kind `particles` (a template) places a whole list at each of its
  particles, its pose composed with each one's (`q (p - c) + t`, `q qc`; `c` the template's center, its boundary's by
  default). Two levels (`MaxNestingDepth`: a template places no template; `ParticleNesting.check`), so memory is
  copies + placements, not copies x placements. An expanded instance's identity its path (`ParticlePath`: its top
  particle and its index in the template), one index by the top particles' prefix sums (`getExpansion`, cached; none for
  a list without templates). `ParticleNesting.flatten` the reference (the templates' target, entity and compartment ids
  moved past the top list's; an instance without an entity or compartment its top particle's); `Particle.getBoundary` by
  the copies' spheres. Drawn by the leaves only: a template never a target geometry; drawn as it is where a GPU culls
  the store's (its copies expanded there: the target representation's store object), else the particle representations
  draw `flatten`'s list, their loci the given list's (`toFlatLoci`, `fromFlatIndices`). Themed by its leaves by level,
  no copy expanded (`getThemeList`: a slot list of its top list's leaves, `getTopList`, and each template's,
  `getLeafList`, in the flattened list's ids, `getIdSpace`). What it hides as drawn whole (the GPU's occlusion primed,
  as a flat list's density grid): its templates' grids placed by their copies, into the blocks a copy covers whole
  (`getDensityGrid`: a block on a copy's edge none, the gaps between copies open). Read and written by packs (formats.md
  §3). Loci by path sets: `Particle.Loci.indices` the top particles held whole (a copy its every instance), `partial`
  the copies held in part (ascending tops, a template particle set each), canonical (`createLoci`: a set neither empty
  nor all, no top in both), so loci compare by their parts; one instance (`ofInstance`), a copy (`ofCopy`), template
  particles in every copy (`ofTemplateParticles`), queries by level (`selectTop`, `selectInTemplate`: a template's
  particles tested once), `union`, `intersect`, `subtract`; size, bounds (a whole copy by its template's sphere placed,
  a copy's many held particles by their set's sphere, once a template and set: the isg 2x2x2's half in every copy 21 ms,
  not 316) and labels by path (`Particle 2 › Particle 7`). Nothing a copy expanded but where asked (`forEachInstance`,
  `toFlatLoci`). Why not the flattened list's indices: a loci of a template particle in every copy, or of the whole
  list, would be a set as large as the expansion.
- **Sequence** (`model/sequence/`): protein, DNA, RNA or generic sequences with seq ids and microheterogeneity;
  alignment (`alignment/`).
- **Shape** (`model/shape/`): structural only; graphics builds the renderable one.
- **Location and Loci unions** (`location.ts`, `loci.ts`): every kind the plugin can pick, label and highlight.
- **Granularity** (`Loci.Granularity`): the structure levels (element … structure, the `*Instances`) and a level set per
  other kind: a volume's `cell` (as picked), `segment` (its segmentation's segments holding the cells; as it is without
  one) and `volume` (the whole, every instance); a shape's `group`, `instance` (every group of the picked instances) and
  `shape`; a particle list's `particle` and `particleList`. Each level acts on its kind only and returns any other loci
  as it is. `GranularityOptions` lists the structure levels only (v5's picking menu). Why: a selection of any kind picks
  at its kind's level; one table keeps them in one place, and the structure levels' dispatch is unchanged (measured:
  `applyGranularity` interleaved old and new in one process, within noise).
