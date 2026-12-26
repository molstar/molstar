# Review: the words of `view.describe()` (2026-12-25)

Headless Chrome, 25 probes. Holds: values equal the drawn ones for distances, angles and the parts' dihedrals with their sign (−159°, 178°, 175°); the other frame of an NMR entry
(4.68 → 4.87 Å, a document's and a person's); copies (`A (ASM-1)` to `A (ASM-2)`); insertion codes; author and sequence numbers; ends of several atoms; removed measurements; a marker that
does not read; 1TUP all selected 2 ms, 2,000 distances between chains 149 ms; logins and signed queries are cut from addresses, no ref is said. With the builder, worst first:

1. Names of a file are not cleaned: chain, residue, atom, entry and entity names and a measurement's unit forge a line `problem: …`; a 20,000-letter residue name gives a 40,035-letter line.
2. Empty default components are said as there: 1CRN "component: Ligand", "Water", "Ion", all 0 atoms.
3. After a person moves one of two structures a document's distance between them stays 30 Å, in the words and in the picture; the atoms are farther apart.
4. A component's `label` text is not said, only "representation: MVS Custom Label" above the components.
5. Mesh or texts hidden alone: the node's first shape decides for all.
6. A text a person or a document (`label_template`) wrote over a value is not said.
7. Primitives with `instances` are said once, at the place where they are not. 8. Two structures of one name, two alternative positions: ends read the same.
9. Components are not limited: 131 give 263 lines. 10. Texts: quotes, control and direction characters, a halved emoji. 11. "-0°", opacity 0.

Not checked: density, coarse models, a superposition by command, a person's own measurement across two structures.

Second read (Chrome, 20 probes). Holds: in `describe()` no name of eight fields makes a line, nothing is longer than 700, 2 million characters in 1 ms; the ends of three structures of one
entry; "as it was before … was moved" after a command, a superposition, a redo and a page update, gone after an undo and a reset; a person's distance across two structures follows its moves
(25.21, 56.00, 83.88 Å) and its reset; the parts' own distances after `superpose`. A drag was not made by pointer (it runs the same command). Rests, worst first:

1. "component: Water: none here" where the 103 waters are there and hidden (`contents.set-visibility` takes them out of the component); the same with Ligand and All.
2. Names are raw outside `describe()`: messages, history steps, the log, the focus label, the parts' issues and hints.
3. Unquoted one-word names that read as the program's: `(hidden)`, `none`, words joined by U+2800. Persian and Sinhala names lose their joiners.
4. An empty default component of the parts is said ("component: none here", twice a structure): these are in the document's order, so `isAsked` holds.
5. A volume's level is not said ("volume-representation: Isosurface").
6. Following a moved structure looks small, not tried: a hidden param on `MVSBuildPrimitiveShape` (structure's cell → its last transform's), read by `getDependencies` as `CoordinatesWithBoxes`
   does and written by `writePlacement` where it inserts the first transform. `dependsOn` is untouched, so §3's comparison does not point it back, and an undo restores it. To settle: a
   transform cell removed later leaves the param waiting ("Unresolved dependency"); the document must merge the param, not replace it, when its primitives change.

## Third read: 1 and 2 again, and whether the tests notice

**Both are mended, by running.** 2OCJ: water, polymer and All hidden say `(hidden)`, All says what is left of it
(4 zinc residues once polymer and water are gone), and a ligand it has none of stays "none here". A hostile entry,
title, chain, residue, atom and entity through hover (one atom, all), focus, selection, superposition and its log, move,
reset, contents, measurement, remove and the history: one line and cut in every message, step and label.

Left, small: `contents.get` gives `facts.chains[].id` and `.label` raw (20,029 letters, line breaks); the parts' hint
"X has chain …" names a chain unquoted and up to 1,000 letters.

**Old faults put back** (in what Vitest loads, no file changed; `mount-describe`, `text` and `codes` tests, and for the
survivors hover, focus, superposition, words, the parts and the mount tests):

- Red, as they should: hidden said absent, the volume's level, a raw value in a message, a raw scene label, the hover's
  entry line, a raw residue, the structure's name, own words unquoted, `(hidden)` unquoted, U+2800, joiners, the cut,
  the flag off the primitives.
- **Not seen by any of them**: an empty component nobody asked for said again (the test's preset makes no empty one); a
  raw chain name in `selection/words.ts`; the hover's atom and entity; the focus list's entity; the superposition's
  chain name; the entity's label in the contents; the entity in `hidden: …`; the raw text of issues in `describe()`;
  the parts' issues. Some have a second guard behind them (a message is cleaned again when it is filled in), so not each
  is a hole; each is a line that can go without a test noticing.
