# slice-30: the color and size themes of structures, timed

## Asked

- "Audit the structure color and size themes." "I'd time the themes (e.g. chain, entity, sequence, residue name,
  secondary structure) for slow per-atom lookups, like the one already fixed in the element index theme." "Look for any
  performance issues."

## Decided

- A value that all atoms of a chain share is kept by the chain's index, by model (`theme/shared-value.ts`, `byChain`);
  one the atoms of a residue share, for those that follow each other (`byResidue`). Not for a residue's name or its
  accessible area: with microheterogeneity, and for atoms left out of the computation, the atoms of a residue differ.
  Coarse elements are asked one by one: their chains are split by asym id alone and can be of several entities.
- A coarse element's entity source is that of the middle of its range, as its sequence id is: "Entity source change
  ok".
- An independent review: "Independent review".
- What was left open then: "Molviewspec is out of scope. Look at the other open issues".
- A second independent review: "Commit. Then independent review".
- What the second review left open: "Commit. Then look into the open items". Each model is read by its own data. A bond of a
  custom element property is colored as its atoms, as in other themes. SB NCBR's charges by atom stay a map's lookup
  (90 ns an atom): an array an atom would change the property's published data to save 12 ms of 238k atoms.
- What was left open last, PDBe's and RCSB's themes reading the first model's report only: "And fix the last open item".
  One place reads a property for a structure's models (`CustomModelProperty.attachToModels`), for the eight themes that
  had a loop each or none. It fails where no model could be read, not where one could not: a second file without a report
  would take the first's colors away. It is seen where one structure has several models (`StructureFromTrajectory`,
  files put together); "All Models" makes a structure each.
- The third review ("Then independent review") found the properties' two kinds too few: a report is neither of all
  models of a file nor of one frame. A third, `per-model`, holds it by the model's number in the file, which a frame of
  coordinates now keeps (`Model.getNumInFile`). It replaced a search by atom ids, wrong where they start again in each
  model, and gave RCSB's and PDBe's frames their model's report, read once.
- A fourth review, of what the third had not seen ("After that do independent review of unreviewed theme work"): an
  undo reached only the model shown, as `per-model` values are of one; the properties node now resets each it set.
  Tracks read as themes do. One rule for whose a value is: the caches of scores and charges by a column of atom ids are
  gone, their values kept as the properties are.
- No table of colors for a palette or a scale. A scale costs about 11 ns a color, a table 2 to 3 ns: some 2 ms of a
  238k-atom structure, for 4 % of the colors being off by one step of 255. The same arithmetic with the channels read
  once saves 1 to 2 ns: not worth its code.

## Delivered

| What | Verified by |
|---|---|
| A chain's color once a chain: Chain Id, Polymer Chain Id, Entity Id, the sequence's length, an entity's sources | every theme's colors as before, on six structures (atoms, text and binary files, two models, an assembly, a capsid, coarse) |
| A residue's color once a residue: Sequence Id, Entity Source; the last name's or area's color kept: Hydrophobicity, Accessible Surface Area | the same; faults planted in the source, each that changes a color seen by a test |
| An area's element found by subtraction where a unit's are consecutive | a test of units with gaps |
| Atom Id's names collected once a structure | the same colors |
| Themes that threw on coarse elements: Atom Id, Entity Source where entities have sources, six themes where an entity has no sequence | a test of a structure of two models, each of atoms, spheres and gaussians |
| Accessible Surface Area: the root's unit looked up when the unit changes (`AccessibleSurfaceArea.createGetValue`) | the same colors on the six structures; a unit asked for in two structures in turn |
| pLDDT, QMEAN, PDBe's quality report, SIFTS, SB NCBR's charges by residue: once a residue | the same colors with made-up values on a ribosome, atoms and bonds; faults planted in each |
| Partial Charge, and SIFTS for a bond: none for a coarse element | tests that fail with the old code |
| PDBe's quality report by one issue: bonds as their atoms; SB NCBR: one console line a theme for atoms without a charge | the same |
| Themes of a model's property are colored again when its values are others (`modelPropertyHash`): seen for another model of a file with pLDDT from B-factors, PDBe's, RCSB's and QMEAN's; SIFTS's values are one set a file | tests of a file of two models, and of B-factors, scores and versions alone |
| RCSB's themes, SIFTS's label: none for a coarse element | tests that fail without the check |
| pLDDT, QMEAN and SB NCBR's charges by the model's own data, also for several files in one structure; a custom element property's too | tests of two models of a file, two files, and frames of coordinates, which keep one theme |
| Coarse elements: no SB NCBR label, "Not in the report" from PDBe, no value of a custom element property beside atoms | tests that fail without the check |
| PDBe's and RCSB's reports, the clashes and the residues with them: each model's own | tests of two models of a file, two files, one of them without a report or not of the PDB, one download; faults planted |
| Frames of coordinates: the report, scores and charges of the model they move, one theme as they play | tests of the second model's frames, one of them numbered as the first, ids that go on or start again |
| A report that cannot be read: asked once a file | tests that count the requests |
| RCSB's and pLDDT's hover lines: none of a coarse element; the query and line of confident residues after a switch of model | tests through the classic plugin |
| A charge set undone for every model of a file it was read for; a track of several files, one without a report; a read that failed asked again after a minute | tests, and 30 faults planted in the fixes |
| Angle outliers in the hover line, Polymer Chain Id for a chain of spheres of several entities, residues not modeled over frames, no pLDDT line without a score | tests that fail with the old code |
| The first review's findings | its comparison of old and new code again: 1,905 random files, 66 million colors and areas, alike but for what threw |

A ribosome of 237,685 atoms, the colors of its atoms (the walk over them alone: 5.5 ms):

| Theme | Before | After |
|---|---|---|
| Entity Source | 26.5 ms | 7.9 ms |
| Accessible Surface Area | 25.7 ms | 9.2 ms |
| Illustrative | 20.3 ms | 9.3 ms |
| Sequence Id | 17.5 ms | 7.8 ms |
| Entity Id | 16.7 ms | 7.4 ms |
| Hydrophobicity | 13.4 ms | 8.6 ms |
| Polymer Chain Id | 12.1 ms | 7.5 ms |
| Chain Id | 11.3 ms | 7.2 ms |

The themes of values attached to a model, made-up ones on the same ribosome:

| Theme | Before | After |
|---|---|---|
| QMEAN | 20.4 ms | 11.2 ms |
| PDBe's quality report, by count | 21.7 ms | 10.7 ms |
| PDBe's quality report, one issue | 15.0 ms | 10.3 ms |
| pLDDT | 20.6 ms | 9.7 ms |
| pLDDT from B-factors | 13.0 ms | 10.1 ms |
| SB NCBR's charges by residue | 20.5 ms | 11.9 ms |
| SIFTS | 16.6 ms | 9.4 ms |

RCSB's validation themes (about 12 ms) read one map and a scale: left as they are. Assembly Symmetry is asked once an
instance, DNATCO's themes for their own steps: read, not timed.

Element Index, Residue Name, Secondary Structure, Element Symbol, Molecule Type and the size themes have no lookup that
stands out: left as they are.

The last gate, on the merge with `master` (`4b18cfa25`): types, lint, format, workspace and version checks; the quick
and medium tests of every package with the native GPU backends (29,080 passed), the WebGPU ones (1,338) and their heavy
ones (17), the visual smoke cases on WebGL2, WebGL1 and WebGPU. The heavy lane: 421 passed, nine failed, none by this
work. Three of core's pass alone. Four of Seq\*'s and Struct\*'s lookup of a selection: in packages it does not touch, or
failing on this machine before it. Struct\*'s dry run of a preset's preview is at its limit of 4 ms with the code before
as with this (medians of 4.0 and 4.3 ms, 13 first runs each). Fourteen scenes drawn before and after: eleven alike to the
pixel, three as meant (five models by a report, a custom property's bonds, Atom Id on spheres). The themes were not timed
again after the last review's fixes, which no reviewer has seen.

## Cost

Outside the scaffold 82 files, some 3,550 lines added and 680 deleted, 20 of the files tests. No lanes; four reviews by
agents that wrote none of it. Hours were not counted.

## Learned

- A theme that colors by others (Illustrative) gained as much as they did; a memo of its own on top gained nothing and was
  dropped.
- The review found a regression: coarse chains were taken to be of one entity, as those of atoms are, and two entities
  of one asym id got one color. No structure compared had them, and a comment said otherwise: what is shared is checked
  where the model is built, and a test's structure has each case the code tells apart.
- The second review found no wrong color in what the commit keeps, but two planted faults no test saw, one of them in a
  theme said here to be covered: a fault planted is counted as seen when the test that should see it fails, for each
  theme, and a memo is asked for two values that differ.
- It also found what drawing alone shows: themes of a model's property without a `contextHash` count as the same theme for
  another model, and nothing is colored again.
- Two fixes it suggested would do harm. pLDDT's scores kept by model alone: a trajectory of coordinates numbers its
  frames as models, and the scores are read by that number; the model's number in its file is found by its atom ids. SB
  NCBR's charges by residue index: another model would show the first's.
- The third review's findings were mostly of readers beside the themes (a query, a hover line, the options of a param):
  changing how a property is stored means reading every `get` of it, not only the themes'.
- The store of `per-model` values first made a text key a lookup, and a theme looks one up a residue: pLDDT, QMEAN and
  PDBe's 10 to 25 % slower, seen only by timing the themes again after the review's fixes.
- Four reviews found faults, the last two mostly of what the review before had made. Each came from a second way of doing
  one thing (two caches beside the store, a track's own read beside the themes'): what was added last was taken away.
- One finding was wrong: Model Index takes the highest index from the first model, and the plugin sets it alike on all.
- Comparing a theme's colors before and after over whole structures found a theme that threw: no test had drawn it with
  coarse elements.

## Left open

In `packages/graphics/TODO.md`, "Color and size themes".
