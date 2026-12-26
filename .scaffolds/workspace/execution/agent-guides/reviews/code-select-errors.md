# Code review: selection languages, error messages (2026-12-24)

By a fresh reader, on the uncommitted work; about 340 texts on 1CBS and 1TUP, before and after, 18 timings on 21NR.
Sound: distances from center to center, lists, wildcards, ranges, secondary structure, speed, coloring by any language.

| # | Failure | State |
|---|---|---|
| 1 | VMD `within N of X and Y` grouped as `(within N of X) and Y`; VMD's grammar takes all to its right | fixed, from `AtomParser.y` |
| 2 | PyMOL refuses a space inside parentheses | fixed |
| 3 | PyMOL: nothing may follow `around`, `expand`, `extend`; the advice given is false | fixed |
| 4 | PyMOL: an unfinished text prints the parser's regular expressions | fixed |
| 5 | VMD messages that say something false (six texts) | fixed |
| 6 | Jmol: `0` selects everything; `chain = "A"` and its kind nothing | fixed |
| 7 | `bondFlags()` without arguments crashes; Jmol `nucleic`, `dna` too | fixed |
| 8 | A plugin without VMD or Jmol says it reads no PyMOL | fixed |
| 9 | `data.load-url` without a `url`: an internal error | fixed |

Also fixed: a command without its required argument is refused by name (`required` on a param, checked before defaults); `gap` as quick as before
this branch. Checked again by the reviewer: no wrong
selection; 44 fresh nested texts and 150 distances a structure equal counts made without the parser. The wording it
still found is fixed; a sweep checks that what an error tells to write reads. Closed but for the programs themselves and a clean type check.

Not checked: PyMOL and VMD themselves, symmetry copies, several models, coarse structures.
