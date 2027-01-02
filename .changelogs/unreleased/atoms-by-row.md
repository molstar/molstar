## Model

- [5.x] Fix a trajectory of coordinates on the second or a later model of a file whose atoms differ from the first's:
  nothing was drawn, as no atom had a position
- [5.x] Fix one file of coordinates moving several models of different atom orders: the second got other atoms'
  positions. Models of a file with the same atoms in another order no longer share a hierarchy
- [5.x] Fix LAMMPS data files whose atoms are not in id order, as LAMMPS writes them: a trajectory moved the wrong
  atoms. The model has them in id order, as the frames do
- [5.x] Fix the partial charges of LAMMPS data and MOL2 files that mix the atoms of molecules: each atom has its own,
  not another's
- [5.x] Fix PDBQT and PQR files of several models (docking poses) having no partial charges: each model has its own
- [5.x] Fix the anisotropic temperature factors of a PDB file of several models: each model has its own, not the last's
- [5.x] Fix the bonds of MOL and SDF files in the V3000 format whose atom indexes are not 1, 2, 3, ... in order: they
  were missing, or between the wrong atoms
- [5.x] Fix the bonds mmCIF's `molstar_bond_site` lists: missing in a second or later model whose atoms differ from the
  first's, and between the wrong atoms where a file's atoms are not in the order of its chains and residues
- [5.x] Fix a CIF core bond to an atom the file does not give being listed as one to the first atom
- Add `Model.getAtomRows`: the rows of a model's atoms among its own in the file, by which frames of coordinates and
  `IndexPairBonds` number them, `AtomRow`: the type of such a number, which is not an `ElementIndex`, and
  `Model.orderByAtoms`: values by rows in the model's order of atoms

## IO

- `MolFile.atoms` has the `id` of each atom of a V3000 file, by which its bonds name them
