# Kinemage: the Struct\* entry

`@molstar/kinemage-extension`'s Struct\* entry: the kinemage format (`.kin`), read as v5 reads it. The engine part
(`kin.ts`, `model.ts`, `prop.ts`, `reader/`) is v5's and stays as it is; the Prism part (`prism-*.ts*`) is untouched.
This spec is for the Struct\* code (`src/struct-plugin.ts`, `src/struct/`); code comments cite its sections.

## Plugin part

- **Lazy** (plugin › Extensions › Lazy): the stub declares the format (`KIN`, the engine reader's name; text, category
  `other`: its reader's visuals, not the structure presets); a `.kin` file opened through Home's Open files or a drop
  loads the part (EC-54), then is read. The loaded part is `src/struct/plugin.ts`.
- **A file with no kinemage fails the load** (its message "The file holds no kinemage"): v5's parser makes a kinemage of
  any text and its reader succeeds with nothing; the part's reader counts the lists and fails without one.
- **Sessions**: its transformers (`sb-kinemage.*`) are its session kinds (`sb-kinemage:*`), declared by the stub: a
  session holding a kinemage loads the part first (EC-140). The shapes' representation is the engine's
  `shape-representation-3d`, which no composition lists yet: kept as placeholders in a fresh plugin (Struct\*'s TODO).
- **The engine hook** registers v5's reader (`KINFormatProvider`: the parse, a visibility controller per kinemage, a
  shape per list kind: dots, vectors, ribbons, balls), undone with the part. Each shape is a root of the scene, with its
  eye.
- **Not yet** (the viewer part): the conditional rail tab "Kinemage" (views, frames, masters, groups with eyes, Next
  frame) is the next slice's; until then the groups' and masters' visibility and the views are not reachable from the
  Struct\* viewer.
