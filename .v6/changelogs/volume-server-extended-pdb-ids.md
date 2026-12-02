## VolumeServer: extended PDB ids

- `idNormalization` config prop (`--idNormalization TYPE MODE`): rewrites request ids of a type before `idMap` maps
  them to a path. `pdb-extended` turns legacy PDB ids into extended ones (`1ABC` → `pdb_00001abc`), so storage named
  by extended ids (e.g. `x-ray '/data/${id.substr(9, 2)}/${id}.mdb'`) serves requests by either id; `pdb-legacy` does
  the reverse for storage still named by legacy ids. Other ids are only lowercased, as before; an unknown mode fails
  at startup. VolumeServer 0.9.8 (ported from #2085)
