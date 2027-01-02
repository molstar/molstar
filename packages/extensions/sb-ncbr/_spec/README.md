# SB NCBR: the Struct\* entry

`@molstar/sb-ncbr-extension`'s Struct\* entry: the partial charges a file carries (and the tunnels, below), as v5 reads
them. The engine part (`partial-charges/`, `tunnels/`) is v5's, but for each model read by its own charges. This spec is
for the Struct\* code (`src/struct-plugin.ts`, `src/struct-viewer.tsx`, `src/struct/`); code comments cite its sections.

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
  the picking granularity), of the set the atom's model reads; none for a coarse element. A model's charges are read at
  its first hover (from the file, at once), the line shown from the next.
- **The hover line needs the part loaded** (a gap from v5, where the property was always registered): before the first
  use (the theme, the preset, a charge command, the Charges section) a hover over a charged file has no charge line;
  loading the part for a hover would load it at the first pointer move over any such file.
- **The charge track** (`sb-ncbr.charge`, "Partial charge", plugin › Sequence › Tracks; `charge-track.ts`): a residue's
  charge (its atoms' sum) of the set read, a bar up or down in the theme's colors over the largest of the sets the
  structure's models read, as the theme's, its cell the hover line's number (`chargeText`). For a file with charges;
  another set set, it is drawn again. Not on by itself, though its data is in the file: the band starts with no more
  than before. The tunnels are not a value a residue: none.
- **Charge sets** (v5's property param `typeId`): `sb-ncbr.charge-sets { structure }` (a read: each set's id, method and
  whether it is read) and `sb-ncbr.set-charge-set { structure, set }` (a step: a param update of the model's properties
  node, every load's, plugin › Loading › Hierarchy; inserted when a tree has none). The engine recomputes what reads it,
  so what is colored by the charges is drawn again, and an undo or a session is the node's set too (the hover line reads
  the set again at its next hover). A node taken out (an undo of its insertion, on a tree without one) sets the property
  back to its defaults; the provider's default set is a placeholder (0), read as the file's default set (1, else its
  first: `readTypeId`). The stub declares the property (`session.properties`): a session whose node names it loads the
  part first.

### Tunnels

- **`sb-ncbr.load-tunnels { source?: 'pdb' | 'alphafold' | 'url', id?, url?, structure? }`** (a step): v5's "Download
  Tunnels" sources (PDB ids and UniProtKB accessions, comma or space separated: ChannelsDB's `/channels/pdb/<id>` and
  `/channels/alphafill/<id>`; a URL of ChannelsDB's JSON) or a loaded structure's PDB entry (v5's preset; a source, an
  id or a URL beside it is `struct.data.invalid`); the server the engine's `channelsdb-server` config, else
  ChannelsDB's. Each answer read through the run's asset manager (the read policy judges it, EC-344; v5 fetched
  directly); a failed read names ChannelsDB, a read the policy refuses keeps its `struct.security.*` code and words; an
  answer with none says "ChannelsDB lists no tunnels for …" and changes nothing.
- **Every tunnel of every list a shape** (v5's preset's: its data, its shape, its representation; v5's action showed the
  first only), a root of the scene with its eye, named "Tunnel <id>" with its type (a scene kind of the extension: the
  engine's shape is "Surface" for every one); colors distinct, in order (v5's were shuffled named colors). The shape's
  params (color, mesh or spheres, sampling rate, radii) are its node's. All in one step. Idempotent a source: each
  tunnel's node carries its source's key (`pdb:1tqn`, `alphafold:q8w3k0`, `url:<url>`), a source in the scene is not
  read again ("The tunnels of … are loaded already"), an id given twice is read once; the preset applied again adds
  nothing.
- **The preset** `ext:sb-ncbr-tunnels` (v5's `sb-ncbr-preset-structure-tunnels` an alias): the automatic look, then the
  entry's tunnels; for one model of a PDB entry.
- **Sessions**: the four tunnel transformers are the extension's session kinds (`sb-ncbr-tunnels:*`): a session holding
  one loads the part.

## Viewer part

- **Home's "Tunnels" section** (viewer › Places, Home import section), its view a chunk loaded when it first shows: v5's
  form (Source: PDB, AlphaFold DB, URL; PDB Id(s) `1tqn` and UniProtKB AC(s) `Q8W3K0`, v5's examples, or the URL) and
  Load Tunnels (busy while it reads; the outcome in the status line).
- **The inspector's "Charges" section** (viewer › Places, Inspector section) for a structure whose file carries charges
  and what is under it: its `when` reads the scene's facts (`SceneFacts.categories`, nothing loaded to ask, one state a
  structure); its view a chunk loaded when it first opens: "Charge set", the file's sets by method, the one read chosen;
  a pick runs `sb-ncbr.set-charge-set`, and every command (an undo too) reads the sets again. The gradient legend is the
  theme's help in the representation's inspector (viewer › Looks › Theme help), not repeated here.
- **Not yet**: the Scene other row "Tunnels" (a list with label, type, color, eye, focus): the tunnels are the scene's
  root shapes, each with its own row and eye, as v5's are root nodes.
