# G3D: the Struct\* entry

`@molstar/g3d-extension`'s Struct\* entry: the G3D genome-model format (`.g3d`), read as v5 reads it. The engine part
(`data.ts`, `model.ts`, `format.ts`) is v5's and stays as it is. This spec is for the Struct\* code
(`src/struct-plugin.ts`, `src/struct/`); code comments cite its sections.

## Plugin part

- **Lazy** (plugin › Extensions › Lazy): the stub declares the format (`g3d`, binary, category `other`: its reader's
  visuals, not the structure presets) and the hover line `g3d.position`; a `.g3d` file opened through Home's Open files
  or a drop loads the part (EC-54), then is read. The loaded part is `src/struct/plugin.ts`.
- **The engine hook** registers the reader (v5's `G3dProvider` with Struct\*'s visuals), v5's "Load Genome 3D (G3D)"
  action (a URL, read by ranges: `data.run-action`) and the query symbols (`g3d.haplotype`, `g3d.chromosome`,
  `g3d.region`); all undone with the part.
- **The visuals** are v5's (the model, its structure, a cartoon per haplotype colored by polymer instance, size 0.25),
  each haplotype a component node named by it (v5's are selections, which Struct\*'s scene does not list as
  components). The names they draw with are registered through the look at `init` (plugin › Themes › On demand).
- **The hover line** is v5's (`Start: 400000 | resolution 200000`) for one sphere.
- **The resolution** is the trajectory node's param (v5's `G3DTrajectory`): the state tree's form. Not yet an inspector
  section of its own (the design's "Resolution").
