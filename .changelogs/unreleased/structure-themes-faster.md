## Graphics: color themes

- [5.x] Fix the Atom Id color theme throwing on a structure with coarse elements (spheres, gaussians): they get the
  default color
- [5.x] Fix the Entity Source color theme throwing on a structure with coarse elements and entity sources: a coarse
  element gets the source of the middle of its range
- [5.x] Fix the Residue Name, Residue Charge, Hydrophobicity, Molecule Type, Secondary Structure and Cartoon color
  themes throwing on coarse elements of an entity without a sequence (as in a G3D file of two haplotypes)
- [5.x] Fix the Partial Charge color theme giving a coarse element the charge of an unrelated atom
- Color themes of a chain's, a residue's or a residue name's value look it up once for it, not for every atom (a
  ribosome of 238k atoms, its atoms' colors: Entity Source 27 → 8 ms, Illustrative 20 → 9 ms, Sequence Id 18 → 8 ms,
  Entity Id 17 → 7 ms, Hydrophobicity 13 → 9 ms, Polymer Chain Id 12 → 8 ms, Chain Id 11 → 7 ms, Accessible Surface Area
  26 → 9 ms; a capsid of 2.4M atoms: Entity Source 177 → 49 ms, Entity Id 141 → 48 ms)
- [5.x] Fix the Polymer Chain Id color theme where coarse elements of one chain id are of a polymer and of another
  entity: each by its own, where the first's counted for all
- [5.x] Fix the Operator HKL color theme throwing for a structure without atoms
- [5.x] Fix where the Trajectory Index color theme applies: where any model is of a trajectory, not only the first
- Atom Id: its names are collected once a structure, not once a representation (the capsid: 18 ms each)

## Model

- Add `per-model` custom model properties (`CustomModelProperty.Type`): of a model of a file and of the frames of
  coordinates that move it, beside `static` (all models of a topology) and `dynamic` (one model or frame)
- Add `Model.getNumInFile`: the number a model has in its file, which for a frame of coordinates is that of the model it
  moves (`modelNum` is the frame's index)
- Add `CustomModelProperty.attachToModels`: a property read for each model of a structure (for a theme's
  `ensureCustomProperties`: `ensureModelProperty` of `@molstar/graphics/theme/model-property`), and `isToAttach`:
  whether any is left to read
- Add `AccessibleSurfaceArea.createGetValue`: `getValue` for many locations
- [5.x] Fix the SIFTS label of a coarse element: it had that of an unrelated residue

## Plugin

- [5.x] Fix the color theme and label of a custom element property (`CustomElementProperty`): each model of a structure
  by its own values, where the first model's colored all and the others had no label; none for a coarse element beside
  atoms, which got an atom's; a bond by its atoms, not in the default color. The property is read for every model of a
  structure colored by it, and can be `per-model`

## Plugin UI

- [5.x] Fix the sequence panel over a trajectory of coordinates: residues that are not modeled are gray in every frame,
  where a frame's index was taken for a model's number

## Extensions

- [5.x] Fix pLDDT and QMEAN scores where a file has several models: each is colored, labeled and selected by its own,
  not by those of the one read first. The frames of a trajectory of coordinates have the scores of the model they move
- [5.x] Fix the pLDDT and QMEAN color themes mixing up the two where files of one structure number their metrics
  otherwise, and the pLDDT hover line of a coarse element: it has none
- [5.x] Fix SB NCBR's Partial Charges where a structure has several models: each by its own charges, all on one scale,
  where the first file's or model's were read for all; a model without charges no longer fails the theme
- [5.x] Fix SB NCBR's charge label throwing on a coarse element: it has none
- [5.x] Fix RCSB's validation themes, clashes and "Residues with Clashes", and PDBe's Structure Quality Report, in a
  structure of several models: each model by its own report, where only the first's was read and its clashes were taken
  for every model's. A file without a report keeps the default color beside one that has it, whichever is first; no
  report is asked for a file that is not a PDB entry
- [5.x] Fix RCSB's validation themes and PDBe's Structure Quality Report over a trajectory of coordinates: every frame
  by the report of the model it moves, read once, where a frame's index was taken for a model's number
- [5.x] Fix RCSB's Geometry Quality hover line throwing on, or naming another outlier for, an atom of an angle outlier
- [5.x] Fix the pLDDT hover line saying "NaN (Very low)" of residues without a score (a water): it has none
- [5.x] Fix PDBe's Structure Quality Report saying "No Issues" of a coarse element, in green: it is not in the report
- [5.x] Fix the colors staying those of the model before when another model of the file is shown: pLDDT Confidence from
  B-factors, RCSB's Density Fit, Geometry Quality and Random Coil Index, and PDBe's Structure Quality Report
- [5.x] Fix RCSB's three validation themes and hover lines giving a coarse element the value of an unrelated residue
- [5.x] Fix DNATCO's Confal Pyramids and NtC Tube where a structure has models of several files, and over a trajectory
  of coordinates: each model and frame is drawn by its own steps, where only the first file's were drawn and a frame's
  index was taken for a model's number. Confal Pyramids are drawn for the models of a file whose atoms differ too, and
  NtC Tube is offered where any model has steps, not only where all have
- [5.x] Fix NtC Tube's picked segment: the camera goes to the copy or model it was picked on, not to the first, and no
  segment of another file is highlighted with it
- RCSB's validation report keeps no parsed XML document (1 MB: about 3 MB a model)
- [5.x] Fix PDBe's Structure Quality Report theme coloring bonds by the number of issues where one issue is chosen: they
  get the color of their atoms
- [5.x] SB NCBR's Partial Charges theme reports atoms without a charge once, not a console line for each (24k of them:
  0.2 s in Chrome)
- The pLDDT, QMEAN, Structure Quality Report, SB NCBR Partial Charges (by residue) and SIFTS color themes look a residue
  up once, not once an atom (238k atoms: 13–23 → 8–12 ms)
