## IO

- [5.x] Fix the XTC and TRR readers taking what is not a frame for one: another magic number, counts and sizes that do
  not fit are an error that names the frame (a negative size of an XTC frame never ended)
- [5.x] XTC and TRR trajectories cut short (a run that was stopped) open without their last, partial frame, with a
  warning in the log: XTC gave it made-up coordinates, TRR did not open
- [5.x] Fix the XTC reader for coordinates over 8,388,608 steps apart (8.4 nm at 1,000,000 steps a nm, 84 nm at
  100,000): wrong positions, or never ending
- Read XTC frames of the newer magic number (2023), which GROMACS writes for very large systems
- XTC trajectories decode 1.6 to 2 times as fast (100k atoms, a protein in water: 11 → 5.6 ms a frame)
