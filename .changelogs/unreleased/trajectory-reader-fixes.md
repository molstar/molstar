## IO

- [Breaking] [5.x] Fix the TRR reader failing on frames without a box: the precision comes from the box, else the
  positions, velocities or forces; `TrrFile.boxes` has `undefined` for such a frame
- [5.x] Fix the TRR reader giving frames the times and boxes of records without positions between them

## Model

- [5.x] Fix the times of trajectory frames: each frame has the time its file gives, not a multiple of the first interval
  (pauses, joined runs and changes of stride were lost); XTC, TRR and AMBER NetCDF times are picoseconds, not steps; DCD
  times count the steps between saved frames (`NSAVC`) and convert the time step the right way (a 2 fs step saved every
  1000 steps: 836 → 2 ps a frame)
- `Frame.step` of LAMMPS dumps: the step each frame was written at
- [5.x] Fix the cells of AMBER NetCDF trajectories: their angles are read (a truncated octahedron was a rectangular box)

### Migration

`TrrFile.boxes` is `(number[] | undefined)[]`: check a frame's box before use, since a TRR frame may have none.
