# DNATCO: the Struct\* entry

`@molstar/dnatco-extension`'s Struct\* entry: DNATCO's NtC annotations (the confal pyramids and the NtC tube), read from
the file as v5 reads them. The engine part (`property.ts`, `confal-pyramids/`, `ntc-tube/`) is v5's. This spec is for
the Struct\* code (`src/struct-plugin.ts`, `src/struct/`), and for whose the steps are; code comments cite its sections.

## Whose the steps are

- **A unit's are its own model's** (`unit.model`, never `structure.model`): a structure may have several models, of one
  file or of several, some without steps. They are found by the model's number in its file (`Model.getNumInFile`): a
  frame of coordinates has its index for a `modelNum`.
- **A step is known by its index in its file's list**, so two files' are told apart by the list (`loci.data`), and a
  picked step is looked for in the unit it was picked on: other models and copies have residues of the same ids.

## Plugin part

- **Lazy** (plugin › Extensions › Lazy): the stub declares the two color themes (`confal-pyramids`, `ntc-tube`, in
  Residue Property), v5's two presets and the commands; the first use (a pick of a theme, a preset, a command) loads
  `src/struct/plugin.ts`.
- **Where it applies** (v5's `Dnatco.isApplicable`): a model whose mmCIF carries DNATCO's NtC steps
  (`ndb_struct_ntc_step` and `ndb_struct_ntc_step_summary`); the themes' `applies` reads the categories, the presets'
  the facts (`polymerLengths.nucleic` and `categories`): a fact, never a guess from the residue names. Elsewhere the
  presets are greyed with the reason and the commands refused naming why.
- **The engine hook** registers v5's NtC properties (read from the file when a view or a theme asks: auto-attach off),
  the two representations and their color themes; all undone with the part.
- **Commands**, each a step: `dnatco.show { structure, kind?: 'pyramids' | 'tube', visible? }` (v5's presets' component:
  the nucleic acids, labelled "Confal Pyramids" or "NtC Tube", with the view's representation colored by its theme;
  shown already: unchanged; `visible: false` is `hide`), `dnatco.hide { structure, kind? }`. The steps are read first:
  where they cannot be, `show` and v5's presets make nothing and say why.
- **The presets** `ext:dnatco-confal-pyramids` and `ext:dnatco-ntc-tube` (v5's ids their aliases): the automatic look,
  then `dnatco.show` with the view, one step.
- **The hover line** `dnatco.ntc` (not v5's, once the part is loaded): a nucleotide's step as the track says it, "NtC:
  BB00 (confal 85)". Why: where the band's letters fit no lens opens, and a class was a color only.
- **The hover text** is v5's: the steps' loci carry their label (chain, the two residues, NtC, confal score, RMSD).
- **The NtC track** (`dnatco.ntc`, "NtC class", plugin › Sequence › Tracks; `track.ts`): a nucleotide's step to the next
  one (its first alternate conformation's), a range a class in the pyramids' colors (the step's first half's), its cell
  the class and the confal score, the hover text's numbers; the last nucleotide of a chain begins none. For annotated
  files; not on by itself (as the charge track).
- **Not yet**: the representations are in the pickers only once the part is loaded (the stub declares themes, not
  representations); the theme's per-class color map editor and its legend of classes (the design's Editor place); the
  presets where only a later model of a structure has steps (`StructureFacts.categories` are its first model's: greyed);
  the pyramids highlighted (`eachConfalPyramid`, v5's too).
