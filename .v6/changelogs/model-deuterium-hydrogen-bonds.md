## Model: hydrogen bonds for deuterated structures

- Fix hydrogen bonds (and the other chemistry-based interactions) missing for neutron structures with deuterium or
  tritium (e.g. 3CWH): the chemistry's element symbol maps `D` and `T` to `H`, as the bond computation already does, so
  an N or O bonded to deuterium counts as a donor again; `@molstar/model`'s `typeSymbol` returns `H` for a `D`/`T` atom
