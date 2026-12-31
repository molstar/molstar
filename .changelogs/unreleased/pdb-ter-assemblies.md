## Model

- [Breaking] `LabelAsymIdHelper` and `getAtomSite` (`formats/structure/pdb/atom-site`) no longer take `hasAssemblies`;
  `pdbToMmCif` splits `label_asym_id` at `TER` records regardless of `REMARK 350` assemblies and expands
  `pdbx_struct_assembly_gen.asym_id_list` via `remapAssemblyAsymIds`
- [5.x] Split `label_asym_id` at `TER` records in PDB files with `REMARK 350` assemblies and expand
  `pdbx_struct_assembly_gen.asym_id_list` with the generated chain IDs

### Migration

Drop the fourth `hasAssemblies` argument from `new LabelAsymIdHelper(...)` and the `hasAssemblies` property from
`getAtomSite`'s options object; if you emit `pdbx_struct_assembly_gen` from `REMARK 350`, pass it through
`remapAssemblyAsymIds` (`formats/structure/pdb/assembly`) with the `auth_asym_id` to `label_asym_id` map.
