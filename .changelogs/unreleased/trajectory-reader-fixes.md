## Model

- [5.x] Fix the times of trajectory frames: each frame has the time its file gives, not a multiple of the first interval
  (pauses, joined runs and changes of stride were lost); XTC, TRR and AMBER NetCDF times are picoseconds, not steps; DCD
  times count the steps between saved frames (`NSAVC`) and convert the time step the right way (a 2 fs step saved every
  1000 steps: 836 → 2 ps a frame)
- `Frame.step` of LAMMPS dumps: the step each frame was written at
