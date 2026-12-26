## IO

- [5.x] Fix the SDF reader losing molecules and data items: after a short line in a molecule's properties (the text of
  an atom alias, as `R`), and after a data item with no value (LIPID MAPS' `structures.sdf`: 50,589 → 50,651 molecules)
  (#2128)
- [5.x] Fix the MOL and SDF readers skipping the charges (`M  CHG`) right after the text of an atom alias (#2128)
