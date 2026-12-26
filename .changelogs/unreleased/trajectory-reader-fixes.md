## IO

- [Breaking] [5.x] Fix the TRR reader failing on frames without a box: the precision comes from the box, else the
  positions, velocities or forces; `TrrFile.boxes` has `undefined` for such a frame
- [5.x] Fix the TRR reader giving frames the times and boxes of records without positions between them

### Migration

`TrrFile.boxes` is `(number[] | undefined)[]`: check a frame's box before use, since a TRR frame may have none.

## Model

- [5.x] Fix the times of trajectory frames: each frame has the time its file gives, not a multiple of the first interval
  (pauses, joined runs and changes of stride were lost); XTC, TRR and AMBER NetCDF times are picoseconds, not steps; DCD
  times count the steps between saved frames (`NSAVC`) and convert the time step the right way (a 2 fs step saved every
  1000 steps: 836 → 2 ps a frame)
- `Frame.step` of LAMMPS dumps: the step each frame was written at
- [5.x] Fix the cells of AMBER NetCDF trajectories: their angles are read (a truncated octahedron was a rectangular box)
- [5.x] Fix coordinates swapped between atoms in LAMMPS dumps of a part of the atoms (ids not 1..count) whose order
  changes between frames: atoms are ordered by id
- [5.x] LAMMPS dumps whose atoms change between frames (a group such as the waters near a protein) show each frame's own
  atoms: at the same count they had the first frame's atoms on other atoms' coordinates, at another count they failed to
  load; as the coordinates of a separate topology they are an error that names the frame
- [5.x] LAMMPS dumps with an `element` column (`LammpsFrame.element`) have those elements; they were ignored
- [5.x] LAMMPS data files: no elements made up from masses that are not an element's: united atoms (CH2 was nitrogen),
  beads (72 was germanium), masses in reduced or bulk units or all exactly 1 (a bead-spring chain was hydrogen); such
  atoms have their type's number
- [5.x] AMBER topologies: elements from the file's atomic numbers (`PrmtopFile.atomicNumber`), not guessed from the
  names
- [5.x] Show the bonds a coarse-grained (Martini) topology lists: the distance limits of atoms hid them; up to 10 Å now
- Add `Model.Velocities` (Å/ps) and `Model.Forces` (kcal/mol/Å): those of a trajectory's frame, whenever its TRR, AMBER
  NetCDF or LAMMPS dump file has them, and a GRO file's velocities; they were dropped
- LAMMPS dumps that state their units (`dump_modify units yes`, `LammpsTrajectoryFile.units`) are read in them
- Add `Model.FrameTime`: when a trajectory's frame was saved, with its simulation step when the file has it

## Graphics

- [5.x] Fix the colors by B-factor (`uncertainty`) staying at the first model's when the models of a file differ in them

## Plugin

- `CoordinatesFromLammpstraj` has `unitsStyle`, as the transforms of LAMMPS trajectories and data: for a dump that does
  not state its units (default `real`)
- [5.x] Fix the colors of a `CustomElementProperty` with a value per frame staying at the first frame's
