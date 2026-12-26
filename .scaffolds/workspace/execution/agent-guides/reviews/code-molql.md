# Review: MolQL from the builder as a place (2026-12-25)

Chrome and Node, about 100 expressions. Holds: the atoms equal those of the texts (PyMOL, VMD, Jmol, ChimeraX) for insertion codes, alternates, two copies, sets, surroundings and `not` on a
structure of two copies, and for water, B-factor, helix and a regex on 1CBS; every place takes one (show, color, focus, label, ends, `around`, lists, a word, `superpose`); the same expression built anew changes
nothing; `toMVS` read back says the same but for a focus, which it lists as lost; `describe()` says the residues. A name such as `constructor` or `__proto__` reaches nothing.
`requiredArguments` is asked for only by `expressionProblem`: over 55,778 distinct expressions (built-in queries, keywords, every quoted text of 2,790 files that a language reads) the old and
the new validation refuse the same, and `requiredArguments` would refuse none. No saved 5.x state is in the repository to try.

1. A test that is no test is taken: `'residue-test': MS.ammp('auth_seq_id')`, `5`, `'x'` or `G.all()`, and `'group-by': 'zz'`: ok, no issue.
2. A wrong type gives the engine's words: "v[0](...).has is not a function", "inner.structures is not iterable", "Cannot read properties of undefined (reading 'kind')"; a radius `'5'` "no such place".
3. A cyclic expression or one 100,000 deep throws RangeError at the call (`checkCalled`); one 3,000 deep is an issue without its part's line.
4. A regex with `g` keeps its place between residues: `^.*$` with `g` selects 611 of 1,213 atoms.
5. `MS.ammp('nope')` throws "_ammp[p3] is not a function" in the builder, before any part.
6. A nested regex hangs the page, a document's too; an expression that shares its parts doubles its work at each level (18 levels 22 s).
7. Other key order is another picture (cells made anew, no history step).

Not checked: another model of an NMR entry (the parts have no option for it), an own part with a wrong expression.

## Read again (2026-12-25)

1, 2, 3, 6 and 7 hold in the parts. Over 7,240 selections, and 6,116 more as 5.14.0's own code writes them, the validation refuses what it did; a tree of 12,198 transforms written by 5.14.0 has no
query refused. `expressionProblem` refuses only broken ones there. Key order: same cells both ways. A refused query is saved again as it was, call and text, twice over.

Open:

1. `{ select: { expression } }` skips `expressionProblem` (`where.ts` `readTargetData` returns it as it is): `'residue-test': MS.ammp('auth_seq_id')` given to `selection.set` selects all 1,213 atoms;
   a cyclic one says "Converting circular structure to JSON", one 3,000 deep "Maximum call stack size exceeded". The same expression as a where, in a list or in `around` is refused well.
2. False refusal in own code: `entityDescription` is declared a list, so `match([re, entityDescription])` and `concat([entityDescription])` are refused; both ran before (1CRN, 327 of 327 atoms).
3. Endless patterns let by: `^(?i:C|c)+$`, `^(\p{L}|C)+$` with `u`, `^(µ|μ)+$` with `i`, a group name over 200 letters (28 letters 2 to 3 s, twice that per letter). The first two ran from an opened session.
4. A MolScript text that begins with a comment, or with `molscript:` in a target, is not compiled by `queryTextProblem`: `(core.type.regex (core.str.concat …))` passes; from a session it ran.
5. `decodeValue`: an extra `head` field on a record (`{ name: 'script', head: 1, params }`) makes what is in it "in a call", so its refused query is kept to run, while the issue says it selects nothing.
   By the function only, not by a file edited by hand.
6. Slow ones let by, per atom: `.*.*.*x` 20 ms at 100 letters, 5.8 s at 500; on 1CBS's own entity name 2.1 s for the structure; 200 atoms with a name of 100 letters 6.6 s, of 500 over 30 s.
   `^a?a?…b` with thirty `a?` takes 1.1 s on a name of 8 letters.

## The allow-list reader of `regex.ts`, read as an attacker (2026-12-25)

Node (each pattern timed on texts of 500 letters) and Chrome. 40,907 random patterns that the reader takes: none over 50 ms. What gets by:

1. The reader and JavaScript differ, and the pattern never ends (25 to 28 letters 0.4 to 2.5 s, about twice that per letter):
   - `\X41` and `\U0041` are read as hex (`/i` in `escaped`); JavaScript has an `X` and `41`. `^(\X41|X41)+$`, `^([\X41]|4)+$`. A document with the first hung Chrome on a name of 91 letters (over 24 s).
   - A count longer than the 40 characters looked at is read as letters: `^(a{000…01,})+$` with 45 zeros, `^(?:a{1,999…})+$`. From an opened session it ran.
2. VMD's single quotes drop a backslash, `queryTextProblem` judges the text before that: `name =~ '(C+)\+'` is let by and becomes `^(?:(C+)+)$`. By the functions only: the session fixture has no VMD.
3. The bound is per pattern and text, and a document makes the texts: `str.concat([<480 letters>, ammp('id')])` is another text for each atom, so nothing is remembered. A taken pattern of 0.13 s a text:
   1CBS not done after 25 s. `x.*y` on 2,000 letters and the id: 6 s. The number of patterns in one document is not bounded either.
4. Long texts: a literal in the MolQL needs no file. `x.*y`, taken, on a literal of 100,000 letters: over 16 s. An entity description: 5,000 letters 1.3 s, 20,000 1.8 s, 100,000 10 s (0.8 s without).
   In Node `ATP.*synthase.*alpha` takes 0.16 s at 5,000 letters, 1.2 s at 10,000, over 8 s at 20,000; `\w+-` 1.1 s at 20,000.
5. `checkSteps` counts too little where alternatives that start apart match at different places (each keeps only its own `share`): `^.*R.*R.*R!`, with R the 8 or 12 rotations of `abcdefgh…`, is taken
   and takes 106 and 133 ms.
6. Refused though quick (at most 11 ms on the texts tried): `.*alpha.*beta.*`, `.*(alpha|beta).*(chain|subunit).*`, `^.*protein.*subunit.*alpha.*$`, `^(\d+,)*\d+$`, `(C[0-9]?)+`, `(-chain|-subunit)*`, `^(?!HOH$).*$`,
   `^[A-Z]*\d*[A-Z]*$`; PyMOL's `name C*,N*,O*,C*` where its expression is judged (its text is let by); Jmol's `atomname = "C*C*C*C*C*"`, where the inner `*` is a letter.
   Of 6,162 texts of the repository only the test's own endless one is refused.

Done, all of it: nothing judges a pattern. A document's runs in core's `Pattern` (all states at once), code's own
(`MS.re`, `trustPatterns`) in `RegExp`; a query has one budget of text work (plugin `_spec/security.md`, Bounds). Of 6 only
`^(?!HOH$).*$` stays refused, by name, in a text or a file. The cases: `security/_test/regex-time.test.ts`, `queries.test.ts`.

## `Pattern` and the budget, read as an attacker (2026-12-25)

Node, 1CRN (327 atoms), MVS documents loaded with `loadMVS`; every probe in a child killed after 20 s.

1. **The bound is per query, so a load has none.** 1,000 components with a heavy match: 10.6 s, one hold of 10.5 s. With 2 a node costs 1.8 s: 10 nodes (45 KB of them) hold 18.2 s, so 1,000 (4.5 MB) would
   take about 30 minutes (reckoned, not run). Selectors of `color` add up the same way (4: 1.6 s). A story runs only the snapshot shown, so each one costs when it is played. Labels were not measured (no canvas).
   Bound to set: one budget a load (and a shown snapshot), shared by all its queries, of ten queries' (40M steps and 320 an atom, about half a second of matching), beside the query's own; past it a node selects nothing, said once.
2. **Compiling is charged a step a letter and costs far more** (a `CharSet` asks 128 letters): 1 to 4 µs a letter against about 0.01 µs a step. Patterns of 600 letters put together per atom: 1.8 s within one query's budget.
   Charge what is made (about 100 a letter or class member), before it is made.
3. **2,000 states are checked after the whole source is read.** 990,000 letters as a constant: 1.4 s, with `iu` 3.7 s, 940 MB; 3M put together at run time: 3.8 s, 2.6 GB; `Pattern` alone on 3.9M: 8.5 s, 3.3 GB. `refusedPattern` pays it
   for each selector (4 of 300,000 letters: 3.2 s). Refuse by the source's length first (some thousand letters), and count states while reading.
4. **`RegExp` still gets a text's words in the parsers**, outside any budget: Jmol with 300 `(` and no `)` (315 letters) 13.5 s, 400: 17.9 s (closed: 3 ms); PyMOL `name CA+CA+…!` of 45,000 letters 4.4 s, `resi 111…!` of 50,000 1.7 s. ChimeraX not run.
5. Not text, not metered: 200,000 comparisons of `id` in one selector (23 MB) 2.6 s; 200 comparisons with a name of 1M letters 2.4 s.
6. **Answers are `RegExp`'s**: about 20,000 random patterns in two seeds, six texts each, and all case pairs to U+1FFFF: no difference. Only `(?<a>…(?<a>…))`, the same name twice, is taken where `RegExp` refuses it.
7. **Trust holds**: by reading, only `MS.re`, `trustPatterns` and `readAs: 'host'` mark, the last refused above the run's origin; a copy through JSON has no mark. A look ahead in a document is refused, and runs with `isOwn`.

Done: 1 (`shareTextWork`), 2 and 3 (`Pattern`: 100 steps a letter before it is read, 4,000 letters at most), 4
(`language/bounds.ts`, its fuzz heavy), of 5 the long comparisons, 6 (a name used twice is refused). Open: 200,000
short comparisons in one selector are not counted (they grow with the document); each frame of an animation has a bound of
its own.

## The bound of a load, read again (2026-12-25)

- **Open, the worst: a stranger's document starves the whole page, for as long as it likes.** One with 60 heavy components and a file whose server never answers keeps the bound open and spent. A new plugin's own document then has an empty part (`^C`: 0 atoms, not 202),
  an edit in a third is refused, and both stay so after the first plugin is disposed (`_loadMVS` ends its share only when the file does). Give each plugin its own bound, and never one a load holds while it waits for a file.
- **A selector cut while it is checked** (`refusedPattern`) becomes one that selects nothing: a warning, no cell in error, so no Retry or edit of that cell runs it. Leave it as it is there, as `molQLValidationIssues` does.
- **Short comparisons are the way that is left, and grow with the structure too**: 4V6X (237,685 atoms), one selector of 100 comparisons (11 KB) 0.45 s, 500 (57 KB) 4.4 s, 3,000 (344 KB) over 20 s; on 1CRN 200,000 take 2.0 s. Count the calls of a query, not its texts alone.
- **Frames**: 1CRN, 100 components with the number in a heavy selector animated: 0.21 to 0.29 s a frame, so the page is never free (4 frames a second of the 20 asked). One such: 4 to 10 ms. A transform or a color animated asks nothing again. A bound for a second of playing would end it.
- **Honest and cut**: 4V6X in one load after 95 parts that match a residue number as text, 436 by entity name, 486 by atom name; not cut in 14 s: PyMOL's `chain … and name C*` (1,158), `resn` (468), VMD's `protein` (201). By length: PyMOL's `chain A and resi N or …` past about 4,000 residues, `resi 1+2+…` past about 18,000;
  ChimeraX `/A:1 | /A:2 …` between 2,000 and 4,000 terms (the constants' 2M steps); Jmol's `or` between 4,000 and 6,000 says "Maximum call stack size exceeded".
- **Mended**: 1,000 heavy components 10.6 s → 0.7 s, 1,000 labels 0.6 s; 100 with patterns put together per atom 0.2 s; 25 kinds of text in each of the four languages, ChimeraX too, at most 0.13 s. A saved session of 200 heavy parts opens in 0.3 s (first 1.6 s), 22 made, the rest said once; whether Retry brings them back was not tried.
- **Memory**: no leak found: 21 loads, 21 plugins, 12 opens of a session and 10 more in new plugins stay level (31 and 275 MB); a long text read is held until the next (up to 7 MB). Seven files of mvs and session tests in one worker peak at 440 MB; 1 GB was not reached, and I did not run both folders whole.

Done: the bound is of one plugin and one change (`QueryWork`, `QueryWorkMeter`), a cut selector is a failed cell with
Retry, calls count, tests are asked once a chain, residue or text and lists fused, frames share a bound a second, chains
of `or` and `and` are flat. Tests: model `script/runtime/query/_test/work.test.ts`, `security/_test/queries.test.ts`,
`snapshots.test.ts`, `language/_test/bounds.test.ts`.

Then: the queries of a change give the page its turn each 50 ms (`QueryTurns`, `StructureQuery.ofParts`), say how far
they are and hear a stop; with it the bound is 10,000 steps an atom (`security.md`, The page's turns). Tests: `query-work.test.ts`,
`work.test.ts`, `features/mvs/_test/document-turns.test.ts` (the hostile ribosome medium, its times heavy).

## The page's turns (2026-12-25)

Node, every probe a child killed after 20 s; the Struct\* cases by the whole plugin with a turn at every place one can be taken.

- **Open: an edit that waits behind a frame is made as a frame, in one go.** 4V6X, `asFrame(updateTree(…))` and at once a second `updateTree` of 100 `byres (… around 5)`: both `QueryWork`s have no turns, the edit runs 9.2 s without one. The queue starts it before `asFrame`'s `finally` clears
  `isFrame` (a load sent while a frame's own promise is open: the same). `isFrame` belongs to the update, not to the meter's present: an option of the task that `updateTree` hands to `set(true)`, or cleared as `set(false)` comes.
- **Open: an engine disposed in a turn goes on, with no bound and no turns.** `dispose` sets `change` to undefined, so each query left has its own bound alone. 4V6X, disposed at the third turn: 100 honest parts work 8 s more; 40 hostile ones were not done when killed 19 s later, a timer due at 16 s never fired.
  Struct\* is not hit (its stop is heard: disposed in 6 ms); a `PluginContext` alone is (by reading the classic viewer too). `turn` and `run` should end once the meter is.
- **Small**: `updateTree(…).run()`, with no observer, has no turns and still the bound of 10,000 an atom (300 `around` not done in 20 s, in one go); nothing in the repository calls it so. `document-turns.test.ts:189` still logs `HELD`.
- **Holds**: 38 queries of every kind (1CBS, 1TUP), two of each interleaved at every turn (630,000), and left half way: the answers of one go. In Struct\*, a stop at seven places of a load that changes cells in place: the former scene, atoms too; a second load meanwhile, its Undo, a listener that throws: right.
  An Undo during a load is refused ("still running"). Commands' targets have their own bound. A hidden tab: turns wait for `postMessage`, not a timer (by reading, not run in a browser).
- **4V6X through the plugin** (engine, no canvas): 300 `byres (chain … and resi … around 5)`: 224 in 13.9 s, 6.2M steps each, so reckoned about 390 before the cut; 200 round whole chains 13.7 s, 200 `expand` 1.6 s. Not cut now: 300 by residue number 2.3 s, 600 by entity 0.7 s, 700 by atom name 2.5 s (were cut at 95, 436, 486).
  1,000 hostile: 81 in 14 s. Longest hold 51 to 103 ms. Starving: another plugin's load and edit are whole while the first waits for a file.
- **More than it needs?** No: the frame's flag is the one piece in the wrong place.

Done: the frame's flag goes with the change that begins, a disposed meter ends what is under way (`QueryWorkMeter.dispose`),
a task nobody hears has the lower bound. Tests: `query-work.test.ts`, engine `_test/query-turns.test.ts`.
