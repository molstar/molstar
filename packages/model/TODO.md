# Model: to do

The decisions still open, and defects found in the code. One entry each, with a pointer; an entry leaves when it is
decided or fixed. Spec: [\_spec](_spec/README.md).

## Decisions open

- **Rings of a child from its parent.** The parent's rings whose atoms are all in the child are likely exact for
  children of whole residues; not shown for partial ones ([unit.md](_spec/unit.md) §4).
- **The parent of a remapped unit.** `remapModel` drops it; once `Structure.remapModel` receives the remapped root (B1),
  pass the root's unit with the same id ([unit.md](_spec/unit.md) §3).
- **Per-operator index-pair bonds and shared props.** Symmetry copies share `props`, so index-pair bonds listed per
  operator (`molstar_bond_site` with operator ids) are computed by whichever copy asks first and then serve all of them,
  though [unit.md](_spec/unit.md) §1 and §4 treat them as depending on the operator. No reader sets operator ids today
  (05-model-structure P8); key the bonds by operator, or keep such copies from sharing props, once one does.
- **`model/` imports `props/`** (`model.ts`, `structure.ts`, `properties.ts`, mmCIF export, SIFTS superposition) while
  `props/` imports `model/`: one layer or two?
- **Format properties set by readers are not registered.** `FormatPropertyProvider.set` writes the bag but not
  `customProperties`, so `cifExport` skips values a reader set (CCD `ComponentBond`); the volume provider registers.
- **`focus-first-residue.ts` reads `unit.props.polymerElements`** (plugin core), so it sees only units whose polymer
  elements happen to be computed; `unit.polymerElements` was likely meant.
- **The mass of D and T.** `AtomWeight` (MolScript `mass`, `script/runtime/query/table.ts`) gives them hydrogen's 1.008,
  as it looks up by atomic number. Their own masses (2.014, 3.016) would be right, but would make VMD's usual heavy-atom
  filter `mass > 2` (the VMD transpiler's own example) select them ([properties.md](_spec/properties.md) §2).

## Defects

- `Structure.instances` keeps a unit, with its id, at an identity transform and numbers the other copies above the
  units' ids; without an identity no copy keeps its parent's id, which children and loci assume (README invariant 3):
  loci of the parent remap to no copy. Reached from the plugin (`hierarchy.ts`).
- `Model.getInvertedAtomSourceIndex` (`invertIndex`) sizes its array by the model's atom count but indexes it by
  `atomSourceIndex`, which holds absolute rows of the file's `atom_site` (`sortAtomSite`): for the second and later
  models of a file whose hierarchies differ, the writes fall past the end and the inverted index is zeros. Consumers:
  index-pair inter-unit bonds (`inter-compute.ts`). Which index space `IndexPairBonds` uses (source rows of the file, of
  the model, or element indices for `molstar_bond_site`) has to be settled first.
- `Model.trajectoryFromModelAndCoordinates` reads a frame by the same absolute rows (`getSourceIndexArray`): over the
  second or a later model of a file whose hierarchies differ every position is NaN, and nothing is drawn.

## Particle lists

- **Keys that count.** Lists from mmCIF and Simularium fill `keys` with 0, 1, 2, ..., 4 bytes a particle: without them a
  particle's key is its index already (`Particle.getKey`).
- **A retargeted page written again on any newly mapped id.** The page store rewrites every `retargeted` page where the
  new mapping holds an id it did not, not only pages holding that id (no pass over their particles). Narrow it (ids per
  page, known from the tile) if a view whose mapping grows every step shows it in its cost ([model.md](_spec/model.md)
  §5).
