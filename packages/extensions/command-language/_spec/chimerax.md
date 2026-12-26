# ChimeraX: scope

What the ChimeraX dialect does ([README](README.md) §3.4), written from the command tables by
`src/_test/scope-spec.test.ts` (`UPDATE_SPEC=1` writes it). Beta: read from its documentation, not yet compared with
the program line by line. `spec` is a specification (`#1/A:45@CA`, `ligand :<5`); an omitted one is everything.

## Commands

| Command | Usage | What it does in Mol\* |
| --- | --- | --- |
| `open` | `open 1cbs [2abc …] [coordinates] [name x] [format mmcif]` | Open PDB entries (their first assembly), a predicted structure, a URL or a file given with the script. |
| `close` | `close [#1]` | Remove structures; everything without a specification. |
| `sym` | `sym #1 assembly 1` | Show an assembly of a structure; `~sym` goes back to the file’s coordinates. |
| `show` (`display`) | `show [spec] [atoms\|cartoons\|surfaces\|models] [target acsm]` | Show atoms (without another word), cartoons, surfaces or whole models. |
| `hide` | `hide [spec] [atoms\|cartoons\|surfaces\|models] [target acsm]` | Hide atoms (without another word), cartoons, surfaces or whole models. |
| `cartoon` (`ribbon`) | `cartoon [spec] [suppressBackboneDisplay false]` | Show the cartoon; `~cartoon` hides it. |
| `color` (`colour`) | `color [spec] red\|#ff8800\|byelement\|byhetero\|bychain\|bypolymer\|bymodel\|bfactor\|sequential [target acs] [transparency 50]` | Color by a name or #ff8800, by element, by heteroatom (carbons stay), by chain, by kind of molecule, by structure, by B-factor or along a chain. |
| `rainbow` | `rainbow [spec] [palette rainbow\|blue:white:red] [target acs]` | Color residues from the first to the last, blue to red. |
| `select` | `select [add\|subtract\|intersect\|up\|clear] [spec]` | Select atoms, or `add`, `subtract`, `intersect`; `up` grows to whole residues, then chains (not helices), then structures; `~select` clears. |
| `style` | `style [spec] stick\|ball\|sphere` | Draw atoms as sticks, balls and sticks or spheres: those shown, and the others once they are shown. |
| `surface` | `surface [spec] [color tan] [transparency 50]` | Draw a surface over each chain; `~surface` takes it away, `surface style #1 mesh` makes it a mesh. |
| `transparency` | `transparency [spec] 50 [target acs]` | Make surfaces see-through, in percent; `target ac` atoms and cartoons. |
| `label` | `label spec [atoms\|residues] [text "here"] [attribute name]` | Label residues (name and number) or `atoms`; `~label` takes labels away. |
| `name` | `name site spec` | Name atoms, for later specifications; `name delete` forgets, `name list` lists. |
| `delete` | `delete spec` | Take whole chains or molecules out of the scene (a whole structure is closed). |
| `matchmaker` (`mmaker`) | `matchmaker #2 to #1` | Superpose structures by sequence, on the two chains that align best. |
| `view` | `view [spec\|orient\|initial]` | Frame everything or a specification; `orient` turns the axes to x right and y up, `initial` starts again. |
| `turn` | `turn [x\|y\|z] [angle] [times]` | Turn the view about an axis of the screen, in degrees. |
| `zoom` | `zoom factor` | Move closer by a factor (2: twice as large). |
| `camera` | `camera ortho\|mono` | With or without perspective. |
| `distance` | `distance /A:45@CA /A:60@CA` | Measure between two atoms; `~distance` removes the distances, all or those between atoms. |
| `angle` | `angle /A:45@N /A:45@CA /A:45@C` | Measure the angle of three atoms; `~angle` removes the angles. |
| `torsion` | `torsion /A:45@N /A:45@CA /A:45@C /A:46@N` | Measure the dihedral angle of four atoms. |
| `set` | `set bgColor white` | Set the background; settings that only adorn are passed over with a warning. |
| `graphics` | `graphics bgColor white` | Set the background, as `set bgColor`. |
| `save` | `save image.png [width 1600] [height 1200] [transparentBackground true]` | Save an image of the view as it is then; with a width or a height alone, the other by the view’s shape. |
| `undo` | `undo` | Undo the last step (on its own line). |
| `redo` | `redo` | Redo (on its own line). |

Also `help [command]`, and `open file.cxc`: a script given with this one runs in its place. A command, an option and
a keyword may be cut short while one word begins so.

## Said and passed over

What only adorns the picture: a warning, once, and the script goes on.

| Command | Instead |
| --- | --- |
| `lighting` | Mol* keeps its own light; ambient occlusion and shadows are in the Scene panel’s look. |
| `material` | Mol* keeps its own material. |
| `windowsize` | The page sets the size of the view; `save` takes `width` and `height`. |
| `cofr` | The view turns about what it frames: `view ligand`. |
| `log` | What the commands say is in the Console. |
| `wait` | Each command is done before the next one starts. |
| `ui` | The panels are the viewer’s own. |
| `tool` | The panels are the viewer’s own. |
| `mousemode` | The mouse is the viewer’s own. |
| `stop` | Nothing goes on moving: each command is done at once. |
| `preset` | Looks are in the Scene panel; `style`, `cartoon`, `surface` and `color` draw each part. |
| `echo` | What the commands do is in the Console. |
| `tile` | Structures stay where they are: `matchmaker #2 to #1` lays one on another. |
| `cd` | Files are given with the script. |
| `pwd` | Files are given with the script. |

## Not supported

| Command | Why | Instead |
| --- | --- | --- |
| `align` | Atoms are not paired from a command. | matchmaker #2 to #1 superposes by sequence. |
| `rmsd` | It is measured as structures are superposed. | matchmaker #2 to #1 says it. |
| `size` | Mol* sizes the atoms of a whole component, not of the ones named. | Set the size of a representation in the Scene panel. |
| `fetch` | ChimeraX opens an entry with open. | open 1cbs |
| `alphafold` | Mol* does not compute this from a command. | open alphafold:P69905 opens a predicted structure. |
| `hbonds` | Hydrogen bonds are not drawn from a command. | Show interactions in the Scene panel. |
| `contacts` | Contacts are not drawn from a command. | Show interactions in the Scene panel. |
| `clashes` | Mol* does not compute this from a command. | There is no command for it here. |
| `interfaces` | Mol* does not compute this from a command. | select /A :<5 & /B selects what is near. |
| `crosslinks` | Mol* does not compute this from a command. | There is no command for it here. |
| `pbond` | Lines between atoms are measurements here. | distance /A:45@CA /A:60@CA |
| `volume` | Maps have no commands here. | Load a map from the Volume panel. |
| `fitmap` | Mol* does not compute this from a command. | Load a map from the Volume panel. |
| `molmap` | Mol* does not compute this from a command. | Load a map from the Volume panel. |
| `mlp` | Mol* does not compute this from a command. | There is no command for it here. |
| `coulombic` | Mol* does not compute this from a command. | There is no command for it here. |
| `shape` | Shapes are not drawn from a command. | There is no command for it here. |
| `marker` | Markers are not drawn from a command. | There is no command for it here. |
| `2dlabels` | Text over the view is not drawn from a command. | There is no command for it here. |
| `key` | A color key is not drawn from a command. | There is no command for it here. |
| `clip` | Cutting planes are not set from a command. | Set clipping in the Scene panel. |
| `nucleotides` | Nucleotides are drawn as the cartoon has them. | There is no command for it here. |
| `worm` | Worms are not drawn from a command. | There is no command for it here. |
| `altlocs` | Mol* shows structures as they are; it does not change them. | There is no command for it here. |
| `addh` | Mol* shows structures as they are; it does not change them. | There is no command for it here. |
| `delh` | Mol* shows structures as they are; it does not change them. | hide H atoms hides them. |
| `dssp` | Mol* reads or assigns secondary structure when it loads. | There is no command for it here. |
| `swapaa` | Mol* shows structures as they are; it does not change them. | There is no command for it here. |
| `swapna` | Mol* shows structures as they are; it does not change them. | There is no command for it here. |
| `build` | Mol* shows structures as they are; it does not change them. | There is no command for it here. |
| `bond` | Mol* shows structures as they are; it does not change them. | There is no command for it here. |
| `combine` | Mol* shows structures as they are; it does not change them. | There is no command for it here. |
| `split` | Mol* shows structures as they are; it does not change them. | Name a chain in a specification: /A |
| `changechains` | Mol* shows structures as they are; it does not change them. | There is no command for it here. |
| `renumber` | Mol* shows structures as they are; it does not change them. | There is no command for it here. |
| `rename` | Rename a structure in the Scene panel. | There is no command for it here. |
| `setattr` | Mol* shows structures as they are; it does not change them. | There is no command for it here. |
| `minimize` | Mol* shows structures as they are; it does not change them. | There is no command for it here. |
| `move` | Moving the view or a structure is not read here. | view frames, turn and zoom move it. |
| `roll` | The view does not go on turning from a command. | turn y 90, or Spin in the Scene panel. |
| `rock` | The view does not go on turning from a command. | turn y 90, or Spin in the Scene panel. |
| `fly` | Movies are not read here. | Use snapshots. |
| `morph` | Movies are not read here. | Use snapshots. |
| `movie` | Movies are not read here. | Use snapshots, or export an animation. |
| `coordset` | Trajectories have no command here. | Use the trajectory panel. |
| `measure` | Mol* does not compute this from a command. | distance, angle and torsion measure atoms. |
| `info` | Lists are not printed here. | select says how many atoms a specification has. |
| `sequence` | Use the Sequence panel. | There is no command for it here. |
| `blastprotein` | Mol* does not compute this from a command. | There is no command for it here. |
| `modeller` | Mol* does not compute this from a command. | There is no command for it here. |
| `alias` | New commands are not made by a command. | There is no command for it here. |
| `runscript` | Python is not run. | There is no command for it here. |
| `toolshed` | Nothing is installed from a command. | There is no command for it here. |
| `usage` | help lists the commands. | There is no command for it here. |
| `exit` | There is nothing to quit. | There is no command for it here. |
| `quit` | There is nothing to quit. | There is no command for it here. |
