## Model

- [Breaking] `bondToElementCount` (`props/computed/chemistry/util`) refuses `Elements.H` by type: it missed D and T
- Fix deuterium and tritium (`D`, `T`) read as heavy atoms in the valence model, functional groups and interactions:
  hydrogen bonds from an N or O bonded to D are found, a structure with only D gets no implicit hydrogens, and
  hydrophobic atoms and line-of-sight tests take D as hydrogen. With Terry (`tlq5l`), from #2112
- `StructureProperties.atom.atomic_number`: the atom's atomic number, 1 for H, D and T
- `isHydrogenElement(symbol)` (`model/properties/atomic/types`) tests hydrogen of any isotope by element symbol;
  `isHydrogen(unit, index)` and `bondToHydrogenCount` (`props/computed/chemistry/util`) by atom

### Migration

`bondToElementCount(structure, unit, index, Elements.H)` no longer compiles: it counted atoms typed `H` only, so D and T
were missed. Use `bondToHydrogenCount(structure, unit, index)`, which counts H, D and T.

## Query language

- The PyMOL `hydrogens` keyword selects D and T, and Jmol `metal` no longer does. Each language's element selection
  (`elem H`, `element H`, `element=H`) still selects H alone; VMD's `hydrogen` keeps VMD's atom-name definition
- ChimeraX's hydrogens bonded to `mainchain` and `ribose` include T

## Struct\*

- The `hydrogens` keyword selects D and T
