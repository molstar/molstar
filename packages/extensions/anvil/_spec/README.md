# ANVIL: the Struct\* entry

`@molstar/anvil-extension`'s Struct\* entry: ANVIL's membrane orientation, computed locally as v5 computes it. The
engine part (`algorithm.ts`, `prop.ts`, `representation.ts`, `behavior.ts`) is v5's and stays as it is. This spec is for
the Struct\* code (`src/struct-plugin.ts`, `src/struct-viewer.tsx`, `src/struct/`); code comments cite its sections.

## Plugin part

- **Lazy** (plugin › Extensions › Lazy): the stub declares the commands, the membrane's session kind
  (`membrane-orientation-3d`, the engine's transformer), the property (`session.properties`: a session whose properties
  node names it loads the part) and v5's preset; the first use loads `src/struct/plugin.ts`.
- **The engine hook** registers the property (auto-attach off, as v5's), its query symbol
  (`membrane-orientation.is-transmembrane`) and the membrane's representation; all undone with the part.
- **Commands**, each a step but `compute` and `info` (reads) and `select-embedded` (a view):
  - `anvil.compute { structure }`: what takes long of a show, beside the lane, stopped by its signal (the row's eye runs
    it first, so the show is a short edit); the rows are read again after it, as it is no engine update.
  - `anvil.show { structure, visible? }` places the membrane (computed locally: a moment for a large structure) and
    shows it, one hidden as it was; computed before anything is written, so stopped it leaves nothing; shown already:
    unchanged; `visible: false` is `hide` (the row's eye).
  - `anvil.hide { structure }` keeps the node (its look); `anvil.remove { structure }` takes it away.
  - `anvil.look { structure, planes?, rims?, dashed?, opacity?, color?, radius? }`: v5's representation params, each
    absent kept; neither planes nor rims is refused (hide it instead).
  - `anvil.fit { structure, …ANVIL's settings }` (v5's `ANVILParams`, each absent its default): places it again and
    shows it. The settings are a param update of the structure's properties node (every load's, plugin › Loading ›
    Hierarchy; inserted when a tree has none), the membrane's node under it: the engine places it again for new
    settings, an undo (the first fit's too: the defaults again) and a session.
  - `anvil.info { structure }`: thickness, radius, normal, center (the last two in the structure's frame: a moved or
    superposed one's, where it is drawn), the residues in it, the settings. The membrane is computed on the structure
    the node draws (its last decorator's), its settings in the properties node found through the decorators.
  - `anvil.select-embedded { structure }`: v5's "Residues Embedded in Membrane", through `selection.set`.
  - `anvil.set { ref, path, value }`: one of the membrane node's params by its path (the inspector's form).
- **The membrane track** (`anvil.membrane`, "Membrane", plugin › Sequence › Tracks; `track.ts`): the residues in the
  membrane while it is shown, the residues `select-embedded` selects (one test, `MembraneOrientation.isTransmembrane`: a
  moved structure's atoms where they were, as the planes are), of each copy its own (`readsPositions`). Offered while
  the membrane is shown; hidden, it draws nothing and stays in the band. No hover line: the 3D view shows the planes.
- **Where it applies**: v5's `isApplicable` (atomic, a protein entity of 15 residues or more); elsewhere each command is
  refused naming why. The facts carry the longest protein sequence (`polymerLengths`), so the preset and the row are
  offered without the part.
- **The membrane's node** is a scene kind (`ext:anvil-membrane`) under its structure's Other group, not a root shape.
- **The preset** `ext:anvil-membrane` (v5's `preset-membrane-orientation` an alias): the automatic look colored by
  hydrophobicity, then `anvil.show`, one step; greyed with v5's reason where ANVIL does not apply.
- **Import order**: `prop.ts` and `algorithm.ts` import each other; the Struct\* code reads the settings from `prop.ts`
  (its `MembraneOrientationParams`) and never imports `algorithm.ts` first, or the property's params are empty.

## Viewer part

- **The Scene other row "Membrane"** (viewer › Places, Scene other row), lazy: the stub's `when` reads the facts (a
  protein chain of 15 residues or more); the loaded row's `unavailable` says a coarse model is not atomic.
- **One switch, one row**: `eye` (`anvil.compute` first, then `anvil.show` with `visible`), `about` "Computed here with
  ANVIL", "Computing…" while it does; its node the membrane's, so the inspector shows v5's representation params whole
  (`anvil.set`). The stub and the loaded row share them (`MembraneRowDecl`).
- **Line**: "30.2 Å thick" while shown, "Off · 30.2 Å thick" once placed and hidden, its `about` before.
- **Body**, under the form: Fit… (`anvil.fit`'s form in the command menu, the membrane's settings as its values), Select
  embedded residues, and how it was placed.
