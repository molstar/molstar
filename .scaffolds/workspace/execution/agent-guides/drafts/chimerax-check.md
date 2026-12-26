# ChimeraX and PyMOL beside ours: 20 lines, ten minutes

For the author, to run by hand; not published. No ChimeraX or PyMOL was run by us: what "there" should show is from
their documentation. In ours: the Console, dialect ChimeraX (13 lines), then PyMOL (7). Run a line in both programs, look, note
what differs. Start each with an empty scene.

## ChimeraX

|     | Line                                                    | Compare                                                                                                   |
| --- | ------------------------------------------------------- | --------------------------------------------------------------------------------------------------------- |
| 1   | `open 1cbs coordinates; open 1tup coordinates`          | the numbers, #1 and #2; what each draws at first                                                          |
| 2   | `hide atoms; cartoon; color bychain`                    | which chain gets which color                                                                              |
| 3   | `select #1 & ligand :<5`                                | the count there (ours: 191 atoms, waters and the ligand with it); whole residues or atoms                                       |
| 4   | `name site #1 & ligand :<5 & protein; show site atoms`  | the residues shown (ours: 161 atoms); the cartoon beside them                                                               |
| 5   | `style site ball; color site byhetero`                  | carbons keep the chain's color; sizes of balls and sticks                                                 |
| 6   | `color #1 red; color #1:45 blue; color #1 red`          | residue 45 is red again                                                                                   |
| 7   | `color #1 red; color #1 bychain`                        | no red is left                                                                                            |
| 8   | `color bfactor #1 palette blue:white:red range 10,50`   | which end is blue; the same residues red                                                                  |
| 9   | `surface #1; transparency #1 50`                        | the ligand outside the surface; the cartoon stays opaque                                                  |
| 10  | `surface close; view site; turn y 90; zoom 1.5`         | how close; which way it turns; nearer, not farther                                                        |
| 11  | `open 2ocj coordinates; matchmaker #3 to #2`            | the chains chosen (ours: A on A); RMSD (ours: 0.37 Å over 193 of 194 pairs, 0.42 Å over all)                                     |
| 12  | `hide #2 models; select #3/A:100-110@CA`                | what hides; 11 atoms                                                                                      |
| 13  | `save check.png width 1600`                             | the file's size in pixels; the same frame as on screen                                                    |

## PyMOL

A new scene in both (`reinitialize`).

|     | Line                                                       | Compare                                                                             |
| --- | ---------------------------------------------------------- | ----------------------------------------------------------------------------------- |
| 14  | `fetch 1cbs, async=0; hide everything; show cartoon`       | one object, `1cbs`                                                                  |
| 15  | `select near, byres (organic around 5) and polymer`        | the count (ours: 161)                                                                           |
| 16  | `show sticks, near; util.cbag near`                        | carbons green, the others by element                                                |
| 17  | `spectrum b, blue_white_red, polymer`                      | which end is blue; from 3.92 to 53.12 in ours                                                                   |
| 18  | `color red; color blue, resi 45; color red`                | residue 45 is red                                                                   |
| 19  | click a residue, then `zoom sele, 5`                       | the view goes to what was clicked                                                   |
| 20  | `png check.png, width=1600, height=1200, ray=1`            | the size; the background                                                            |

Known differences, no need to note them: ChimeraX looks a `name` up again at each use, ours keeps the atoms; without
`coordinates` ours opens the first assembly; light, shadows and outlines. Worth most: 3, 8, 10, 11, 15, 17 (a count, a
direction or a number that a picture does not show to be wrong).
