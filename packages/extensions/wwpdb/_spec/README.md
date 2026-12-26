# wwPDB: the Struct\* entry

`@molstar/wwpdb-extension`'s Struct\* entry: the chemical component dictionary's preset and a structure's connections
(`struct_conn`). The engine part (`ccd/`, `struct-conn/`) is v5's and stays as it is (`struct-conn/index.ts` also
exports its helpers by a structure's cell, `StructConnInspection`). This spec is for the Struct\* code
(`src/struct-plugin.ts`, `src/struct/`); code comments cite its sections.

## Plugin part

- **Lazy** (plugin › Extensions › Lazy): the stub declares v5's "Chemical Component" preset (a pure choice, so in the
  catalog from creation without the part) and the connections' commands; the loaded part is `src/struct/plugin.ts`.
- **A CCD file** (a `chem_comp` with `chem_comp_atom` and `chem_comp_bond`, no `atom_site`) is read by the engine's CCD
  format: its ideal and model coordinates are its two models (a load of every model, `models: 'structures'`: two
  structures), its bonds (with their orders) and its atoms' formal charges the dictionary's. Why nothing of the
  extension: the engine reads them; v5's behavior only added the presets.
- **The preset** (`ext:wwpdb-chemical-component`, v5's id an alias; Miscellaneous): v5's params (the common ones,
  aromatic bonds on, the coordinates, hidden); the structure as one component named by its coordinates ("Ideal",
  "Model"), ball and stick, aromatic bonds dashed; hidden, the structure's eye off after its nodes. Applies to a CCD
  file's models only (`StructureFacts.sourceFormat === 'CCD'`, v5's `CCDFormat.is`).
- **The hierarchy** (`ext:wwpdb-chemical-component-hierarchy`, v5's `preset-trajectory-ccd` an alias; a load's Options ›
  Hierarchy "Chemical Component", plugin › Loading › Hierarchy): `wwpdb.chemical-component-hierarchy` builds v5's: the
  ideal coordinates' structure and the model coordinates', the second superposed on the first unless the originals are
  kept (v5's default: kept), each with the preset of its coordinates, the one not shown hidden (v5's
  `shownCoordinateType`, `ideal`); a component missing one set: the one it has. Hydrogens left out unless asked.
- **Connections** (v5's `wwPDBStructConn` functions, by a structure's ref where v5's take an entry id):
  `wwpdb.connections { structure }` lists the file's `struct_conn` (v5's records, a read);
  `wwpdb.inspect-connection { structure, id, keepExisting? }` shows its residues and atoms as components (v5's visuals),
  puts the camera on them and hides the carbohydrate symbols (one step; the number of its atoms found);
  `wwpdb.clear-connections { structure }` removes the inspections and shows the symbols again (one step).
- **No sequence track** (plugin › Sequence › Tracks): a component's dictionary is of a ligand, a connection of two
  residues; neither is a value a residue.
- **Not yet**: the design's Scene other row "Connections" (a searchable list with Inspect and Clear) and Home's
  "Chemical component" section: v5 has neither (its functions are a host's API), so the commands are the reach.
