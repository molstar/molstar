## IO

- [5.x] Fix DCD unit cells with three different angles: alpha and gamma were swapped, in degrees and as cosines

## Graphics

- A `Canvas3D` made after its canvas was sized (later than its context) draws at once, not only after a resize

## Model

- The frames made whole that are kept are bounded by their atoms, between 2 and 16 source frames, instead of always 16:
  400,000 atoms by default, set by `ModelPeriodicity.setFrameBudget` (up to 25,000 atoms nothing changes)

## Plugin

- Components of a list of atoms follow a trajectory's frames without being made again with their bonds between units, as
  static components do
- Static components are made again, not moved onto the frame, where a trajectory frame brings other bonds
