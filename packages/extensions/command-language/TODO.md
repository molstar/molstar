# Command language: to do

What is missing, and what was considered and deferred; an entry leaves when it is done (its `_spec` section says so
then). The spec: [\_spec](_spec/README.md).

## Next

- **Readable targets**: an atom set written back as an address list (`A`, `B:12-14`) instead of source-index ranges
  (`compactExpression`), so the inspector reads it and MVS takes it as schema selectors.
- **A key for the console** (\` was proposed): the plugin's keys name commands (plugin › Keys); opening the Console's
  tab could take one.

- **Struct\***: the console's history and default dialect kept with the preferences (a settings area declared by the
  stub); the drop overlay's words ".pml, .tcl, .vmd, .cxc open in the Console" (the viewer's load option place); a
  whole-viewer drop of a script with the structure files it loads (today the files load and the script waits in the
  composer without them).

## Later

- **MolViewSpec export** of a script's result: in `packages/struct/mvs`, separately.
- **Per-representation colors, sizes and transparency in PyMOL** (`cartoon_color`, `stick_radius`, `sphere_scale`,
  `cartoon_transparency` on one type only): the style layers are per atom over every type (a warning says so).
- **A theme on part of a component** (`spectrum b, …, chain A` where the component holds more): Mol* themes whole
  components, so the rest is colored too (a warning says so); the console could split the component first.
- **PyMOL**: `set_view`, `scene`, maps (`isomesh`), `iterate` with `print`, `set_name`. **VMD**: `mol addfile`,
  `atomselect macro`, `mol rename`, `HBonds`.
- **Jmol** commands: another table on the same IR.
- **ChimeraX**: compare each command with the program (its help says Beta until then); a level for helices and strands
  in `selection.expand`, which `select up` would take.
