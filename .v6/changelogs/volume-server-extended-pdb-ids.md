## Servers: extended PDB ids

- VolumeServer and ModelServer: `idNormalization` config prop (`--idNormalization TYPE MODE` and
  `--idNormalization SOURCE MODE`): rewrites request ids of a VolumeServer type or a ModelServer source before `idMap`
  or `sourceMap` maps them to a path. `pdb-extended` turns legacy PDB ids into extended ones (`1ABC` →
  `pdb_00001abc`), so storage named by extended ids (e.g. `x-ray '/data/${id.substr(9, 2)}/${id}.mdb'`,
  `pdb-bcif '/data/${id.substr(9, 2)}/${id}.bcif'`) serves requests by either id; `pdb-legacy` does the reverse for
  storage still named by legacy ids. An unknown mode fails at startup. VolumeServer 0.9.8 (ported from #2085)
- Other ids are passed through: lowercased by the VolumeServer, as given by the ModelServer, as before. The PDB id
  helpers are shared in `@molstar/common-server/normalize-id`
