# SB NCBR: the Struct\* entry

`@molstar/sb-ncbr-extension`'s Struct\* entry: the partial charges a file carries (and the tunnels, below), as v5 reads
them. The engine part (`partial-charges/`, `tunnels/`) is v5's and stays as it is. This spec is for the Struct\* code
(`src/struct-plugin.ts`, `src/struct-viewer.tsx`, `src/struct/`); code comments cite its sections.

## Plugin part

- **Lazy** (plugin › Extensions › Lazy): one extension, `sb-ncbr`; the stub declares the charge theme, v5's preset, the
  hover line and the commands; the first use loads `src/struct/plugin.ts`.

### Partial charges

- **Where they apply** (v5's `hasPartialChargesCategories`): a model whose mmCIF carries `atom_site`,
  `sb_ncbr_partial_atomic_charges` and `sb_ncbr_partial_atomic_charges_meta`; the theme's `applies` reads the
  categories, the preset's the facts (`categories`). Elsewhere the preset is greyed with the reason and the commands
  refused.
- **The engine hook** registers v5's property (read from the file: nothing is fetched; auto-attach off) and its color
  theme (`sb-ncbr-partial-charges`: charge range, use range, atom or residue charges, v5's params), undone with the
  part.
- **The preset** `ext:sb-ncbr-partial-charges` (v5's `sb-ncbr-partial-charges-preset` an alias): the automatic look
  colored by the charges.
- **The hover line** `sb-ncbr.charge` is v5's: "Atom charge: -0.4000" for one atom, "Residue charge" for more (v5's by
  the picking granularity), of the set read. A model's charges are read at its first hover (from the file, at once), the
  line shown from the next.
- **Charge sets** (v5's property param `typeId`): `sb-ncbr.charge-sets { structure }` (a read: each set's id, method and
  whether it is read) and `sb-ncbr.set-charge-set { structure, set }` (a step: kept in the model's custom-properties
  node, inserted when it has none, so sessions carry it; what is colored by the charges drawn again). An undo takes the
  node's set back; the property follows the tree (`followSets`: the set a command changed read again at each engine
  update, v5's default set 1 without a node).
- **Not yet**: the inspector section "Charges" (its set select and gradient legend) needs a `when` on the viewer's
  sections (the Inspector section place's contract); the set is reached through the command menu meanwhile. A drawing
  colored before an undo keeps its colors until it is drawn again.
