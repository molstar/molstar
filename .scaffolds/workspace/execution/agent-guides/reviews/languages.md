# Review: languages

Of `drafts/languages.md`, against the code of 2026-12-24 and its two siblings. **Run**: single texts through the PyMOL, VMD and Jmol transpilers of the
built `lib/` (VMD's and Jmol's sources are unchanged since; atoms were not counted). **Read**: our source. **Doc**: ChimeraX's user documentation
(`commands/atomspec.html` and the command pages, December 2025), VMD's guide, PyMOL's wiki. **Src**: ChimeraX's public `_atomspec.peg` and `atomspec.py`,
read, not run. Line numbers are of a tree others are changing. `QL`, `SP`, `CL` as in the draft.

**Verdict**: not ready for Gate 1. WORDS-0 is right in cause and too narrow. The ChimeraX selections are mostly right; model numbers, `ligand`, `style`,
`surface` and `color byelement` would be wrong in silence. The extension points are four shapes where one does, and the property is built on the wrong mechanism.

## Must change

### M1. A model number under `~` or beside `|` selects the wrong atoms
Decision 1.1: "a target with one number sets the target's `structures`; the rest is the query". So `~#1` becomes "in model 1, nothing" (ChimeraX: all the
other models) in a target, `ligand | #1/A` loses the ligands of the other models, and `#1/A & ~#1:45` works by luck. No error in any of them.
**Change**: targets do what the draft already has for commands: compile the text once per structure, `#n` being all of it there and nothing elsewhere, as `pymolSelection`
(`CL/language/selection.ts`) does for objects. The reader already carries a query per structure (`per`, `SP/selection/reader.ts`, `asQuery`). `structures: [n]` is only a shortcut for a text
that is one group starting with `#n`. The row "two copies of one entry are refused" goes away, and so do entry ids as a stand-in.

### M2. `#1.1` is a surface in ChimeraX, and here it would be the structure
"`#1.2`: model 2 of an ensemble's entry". In ChimeraX a surface is a submodel of its structure (Doc: tutorial lines `transparency #1.1.1 30`, `mlp protein surface #1.1.1`).
`hide #1.1` hides a surface there; here, for an entry of one model, it would hide the structure's atoms.
**Change**: `#a.b` is read only where the entry has more than one model loaded; else refused: "submodels are not numbered here: `surface hide #1`". Three levels: always refused.
Also write down two readings the draft lacks: `#2.1-3,5` is 2.1, 2.2, 2.3 and 2.5; `#1.2-end`.

### M3. Precedence: one assumption is right, one stated fact is contested, one case is missing
- *A zone belongs to the spec just before it* **[assumed]**: right. Doc: `sidechain & ligand :<4` is side chains near the ligand. Remove the mark.
- *`~` over `&`, with zones*: undefined in the draft. Src: `'~' as_term`, whose inner term takes the zone first, so `~ligand :<5` is `~(ligand :<5)`. Say so: zone, `~`, `&`, `|`.
- *`&` over `|`*: the Doc says so. The grammar in Src is right-recursive with one level, so `A & B | C` reads as `A & (B | C)` there. The two disagree.
**Change**: follow the documentation, and where both signs stand in one level without parentheses, warn: "read as `(A & B) | C`; add parentheses". These four texts are the first rows of
the script a person runs in the program (test 4); until then the page says it.

### M4. Built-in words come before the user's, not after
"`C`, `N`, `Fe`, …: element symbols, after the user's names". Doc: built-in classifications, elements among them, cannot be redefined. With the draft a saved selection named `C` changes every
`color :sti & C salmon`. **Change**: ChimeraX's own words, elements included, first; naming a selection by one is refused. They are **case-sensitive** (Doc: "element symbols always need to be capitalized"):
`c` is unknown and the error says `C`. The draft says neither.

### M5. `ligand` and `solvent` are not the same sets, and a page note does not repair it (question 3)
Doc: `solvent`, `ions`, `ligand`, `main` are mutually exclusive and cover everything; `ligand` includes glycans attached to a chain and bonded sequences under 10 residues.
Mol\*'s `ligand` excludes saccharides and short peptides (Read: `packages/engine/core/src/state/queries/structure/type.ts:111`); Mol\*'s four do not cover all (branched, lipid belong to none).
So `ligand` on a glycoprotein is silently smaller, and `main` has holes.
**Change**: write the four for ChimeraX as a partition, from Mol\*'s: `solvent` = water; `ions` = ion; `ligand` = ligand, branched and lipid, and polymer entities under 10 residues; `main` = the rest.
A row stays *differs* for what remains (another solvent than water, the quarter-size rule). `sidechain & ligand :<4` depends on it.

### M6. `style` before `show` is lost
"`style …` changes what is shown, shows nothing" and `restyle {from shown, to, sel}`. In ChimeraX the style belongs to the atom, shown or not (Src: `atoms.draw_modes = s`).
`style :STI ball; show :STI` and `style solvent sphere; color solvent red` (a tutorial line) before a `show` would do nothing here, then draw sticks.
**Change**: a style per atom beside the display flags in the names model (`CL/struct/names.ts`, `display`), read by a later `show`; a structure starts with stick. No `restyle` in the IR:
`style {sel, style}`. If that is too much for the first slice, `style` on atoms of which none is shown is an **error** with "`show` them first", never a message of success.

### M7. `color byelement` colors cartoons, `surface` wraps the water
- Doc: `byelement` applies to atoms and per-atom surface patches only; `byhetero` leaves carbon as it is. "have `color` theme" paints the cartoon by element. **Change**: both write layers with
  `types` of atoms and surfaces only; `byhetero` as `colorNonCarbons` (`CL/language/pymol/commands.ts`).
- Doc: `surface` encloses biopolymer residues only, one surface a chain, and a part of a chain shows its **patch of the whole chain's surface**. "One surface for a structure's selection" makes
  `surface` alone wrap water and ligands, and `surface ligand :<5` a closed blob in the pocket. **Change**: polymer only, unless the spec has no polymer atom; a part of a chain is a warning, "a closed surface of
  these atoms, not a patch of the chain's". If Mol\* can hide the rest of a chain's surface (`clear` layers, transparency), that is the better reading: one try in the lane.

### M8. `open` loads another thing
Mol\* loads the first biological assembly by default (`SP/load/pipeline.ts:476`), and the host asks nothing else (`CL/struct/host.ts:244`). ChimeraX and PyMOL open the file's own coordinates.
After `open 2hyy` the tutorial's `hide /c` finds no chain C where the first assembly is one chain; worse, a homodimer drawn from one chain has the same chain twice and `/A` means both.
**Change**: `open`, `fetch`, `load` and `mol new` load the model as in the file, with a note naming the assembly there is; `sym #1 assembly 1` is read as `structure.set-assembly`. This is a fix of today's PyMOL and VMD
too. `open 3d6y from rcsb_bio` is refused with that sentence, not read as `open 3d6y`.

### M9. Added words never reach the commands
The command language compiles selections itself: `compileScript(…, { resolveName })` with its own names and objects (`CL/language/selection.ts`), no keyword of the plugin; VMD's takes no options.
So today `show sticks, protein` fails in the PyMOL dialect while `protein` works as a target, and with the draft as written `show sticks, pocket` would too: the draft gives the plugin's words to *completion* only.
There are also two stores of names: the console's (`select lig, …`, ChimeraX's `name`) and the plugin's named selections; a target does not know the first.
**Change**: `ScriptEnv` carries the reader's vocabulary and both selection functions pass it. `select name, …` and `name` write the plugin's named selections, or the page says that they are apart. A test: the three
cases, each also inside a command of each dialect.

### M10. Properties: use the model's own data, not a page-wide function
The draft registers `value` in the page's symbol table, so two viewers with one id and two functions fail. That is the common case, not the odd one: a React component makes the object inside its effect, StrictMode mounts twice,
`dispose` is asynchronous, and the second mount fails with `struct.compose.duplicate-symbol`. A helper that makes two views fails too. "Define it once, outside" cannot be followed when the values come from a fetch.
Mol\* has the right mechanism: data kept on the model (`_staticPropertyData`, `packages/model/src/model/structure/model/model.ts:95`; shared by the frames of a trajectory).
**Change**: one symbol, registered once, `struct.value(id)`: it reads the property attached to the element's own model. The plugin attaches its composed properties to the models it loads. Then:
- two viewers hold two functions under one id, with no counting and no disposal;
- a session opened without the part selects nothing instead of throwing, so the row "the cell fails" and half of `needs` disappear;
- the validator knows one symbol, so `getSymbol` is needed for the older extensions only.
Risk to test: one trajectory object given to two plugins.

"No value" must be `undefined`, `null` **and** `NaN`: JSON gives `null`, and `null < 0.5` is true in JavaScript. A color or a cutoff over missing scores would be wrong in silence.

### M11. One registration shape, and text for its body
From the draft alone I wrote: (a) a PyMOL keyword: 12 lines, `MolScriptBuilder`, `keywordExpression`, three symbols an agent does not know (`exceptBy`, `includeSurroundings`, `'as-whole-residues'`); (b) a property: easy; (c) a command: the IR, whose
kinds the draft never lists, and `mapSelection`; (d) a replacement: `replace: true`, no way to call the original; (e) from the CDN: (a) and (c) need three exports. It is four ideas in two fields of two packages. The IR
(`CommandBody`, some 35 kinds) becomes public API with (c), which "Consequences" does not say.
**Change**: one field, `words`, on any part, plain objects, no helper to import:

```ts
words: [
  { name: 'pocket', about: 'Residues around the ligand', select: 'byres (polymer within 5 of organic)' },
  { name: 'conservation', about: 'Conservation, 0 to 1', values: rows },            // or value: (residue) => number | undefined
  { name: 'pocketview', about: 'Sticks around a selection', args: { around: 'selection', radius: 5 },
    run: 'show sticks, byres (all within $radius of $around); zoom $around' },
]
```

- `select`: text (in `language`, PyMOL by default) or an expression. It is read once at creation, so a bad one fails there with its place.
- `run`: text with `$name`, or `(args, plugin) => …` running the plugin's commands. The draft rejects text because another dialect's arguments cannot be put into it. They need not be: `$around` is a **name** bound to the compiled selection and
  resolved by `resolveName`, `$radius` a checked number. The IR stays private.
- exactly one of `select`, `values`/`value`, `run`; two or none is an error naming the three. `languages?`, `aliases?`, `examples?`, `replace?` as in the draft. `targets.keywords` stays, as the older form of `select`.
- names: `[a-z][a-z0-9_]*`, any case. A hyphen does not read inside PyMOL (Run: `aromatic-ring` stops at `-ring`), so it is refused at creation. The draft gives no rule.

### M12. A property's place speaks two vocabularies
`value(at)` has `at.chain`, `at.resi`; CDN-CALL refuses exactly those two names, with a reason (two numberings, wrong without a sign). `at` has no label numbers at all, so values by sequence position cannot be given.
**Change**: `at` is CDN-CALL's `Residue` (`auth_asym_id`, `auth_seq_id`, `label_seq_id`, `pdbx_PDB_ins_code`, …), and `values` takes the same rows as `colors[].rows`. One table of a person's scores then colors, selects and is a track.

## WORDS-0: right in cause, too small in fix, and partly done already

The cause was as the draft says: the engine has no transpiler registered and layers compile without the reader. **The working tree changed while this was
reviewed**: `heldSelect` (`SP/features/look/layers.ts:446`) now stores an expression for whatever only the reader compiles, and `color-by`, presets and
their previews pass the reader (`readerCompile`, `SP/features/component/index.ts:130`). Uncommitted, not run here. The draft's first item is stale.
The rest is confirmed: `allosteric` stops at `osteric`; an unknown symbol fails validation; open parentheses in Jmol are exponential (Run: 8 take
0.7 s, 9 take 1.6 s). Yes to question 1, with these added:

| | What the draft misses | Change |
| --- | --- | --- |
| W1 | The coloring fault was wider than languages: Mol\*'s own `backbone`, `helix`, `pocket` failed in a layer too, as any added keyword would | the test covers a language, an address, `backbone`, `helix` and an extension's keyword, in `representation.color` **and** `color-by` |
| W2 | `helix`, `sheet` need the computed secondary structure first (`ensure`); nothing in `SP/features/look` calls `prepare` | the test runs `color` on `helix` as the first command after a load of a file without that record |
| W3 | A layer now holds an expression, so its text is gone | keep the text beside it: a session, `describe` and an editor show what was written |
| W4 | The prefix fault is **silent** for properties. Run: `chainbreak` is chain "break", `nameplate` atom PLATE, `resnumber` residue UMBER, `ssbond` every coil, `elementary` element "entary" | the reason to do it now; these are the tests |
| W5 | The boundary at `helper.ts:206` does not cover the operators, which have their own patterns: `bychainlength` reads `bychain length` | each word pattern in `operators.ts`, all three languages. Only after a letter or digit: `c.`, `e.`, `*` have none. `chainA`, read today, stops: a changelog line |
| W6 | **VMD is broken by its own words, in silence.** Run: `name CB CG` and `name CA CB CG` read as "CB, and in a C or G nucleotide": nothing. `resname GLU ALL` is GLU. Refused: `name CG`, `chain X`, `resname ATP`, `resname ZN` | a value's exclusion (`vmd/parser.ts`, `String`) and VMD's keywords become case-sensitive with a boundary: VMD's words are lower case |
| W7 | Quotes in PyMOL's `ss`: `ss 'H'` (the wiki's form) reads as coil, in silence | `unquote`, as the other lists |
| W8 | `getSymbol` cannot come from the runtime table in `QL/compile.ts`: the package is below `model` | an option of `compileScript`; the plugin passes it |

## Three programs' lines, walked through the design

Tutorial or documentation lines, as written there. **R** read, **D** read differently and said, **X** refused, **S** silently wrong, **?** the design does not say.

| ChimeraX | | |
| --- | --- | --- |
| `open 2hyy` | **S** | the assembly, M8 |
| `hide /c` | ? | default level: atoms (Doc). `hide` must take all of stick, sphere, ball and leave the cartoon |
| `ribbon /c`; `hide ribbon` | ? | `ribbon`, `ribbons` are synonyms of `cartoon`: add |
| `color :sti & C salmon` | R | if `C` is case-sensitive and first, M4 |
| `style solvent sphere; color solvent red` | **S** | when water is hidden, M6 |
| `style resist ball` | R | |
| `cartoon suppress false` | ? | an option cut short; the draft lists only `cartoon style` as refused. Refuse with a note |
| `name resist :250,253,256` | R | |
| `show resist` | **S** | ChimeraX leaves out backbone N, C, O where a cartoon is shown (Doc: `suppressBackboneDisplay`): a *differs* row, and a note once |
| `color resist & C gold target al` | X | `l` refuses the whole line: color `a`, note `l` |
| `hide ~:fpp target ar` | ? | `target` is on `color` only in the draft, and `r` (= `c`) is missing. `show … target ab` is what ChimeraX's own log writes |
| `view resist clip false` | ? | ignored, a note |
| `surface #1; color /n fromatoms` | **S**, ? | M7; `fromatoms`, `fromcartoons` unlisted: refuse with why |
| `transparency #1.1.1 30` | **S** | M2 |
| `size :ber stickrad .7` | ? | unknown command, though the IR has `size`: a sentence or a row |
| `select /N:4@C5'` | R | |
| `sidechain & ligand :<4` | **S** | smaller, M5 |
| `#1:asp,glu & (#2 :< 10)` | **S** | zones do not cross structures: always empty. "A warning" is not enough: **refuse** a zone whose reference names another model than what it is intersected with |
| `color bfactor /A range 2,30 palette blue:white:red` | X | "the names Mol\* has": most of Doc's palettes are lists with `:`; read them |
| `hbonds :sti reveal true` | X | good |

| PyMOL | | |
| --- | --- | --- |
| `select br. all within 5 of organic`; `select name CB+CG1+CG2 and chain A`; `select 1foo/G/X/444/CA`; `select br. b<20 & (all within 3 of resn HOH)`; `show spheres, solvent and chain A` | R | segment read as the label chain id |
| `select ss 'H'` | **S** | coil, W7 |
| `select i. \-55` | X | the backslash: read it |
| `select bm. c. C`; `select first resn ARG`; `select bo. i. 23 and n. CA` | X | each says what to write |

| VMD | | |
| --- | --- | --- |
| `resname ALA PHE ASP`; `protein (backbone or name H)`; `sqr(x-5)+sqr(y+4)+sqr(z) > sqr(5)` | R | |
| `index 5` | **S** | the guide: the 6th atom. Here `atom_site.id = 5`, the 5th; `index 0` nothing. `label add Bonds 0/12 0/15` and `measure bond` use it, so they **measure other atoms**; `$sel get index` prints the right index, which does not read back (`CL/struct/atoms.ts:91`) |
| `same residue as within 5 of resname LIG` | **S** | the commonest binding-site line. Compares the author number only: the same number in every chain, waters too. Use the residue key |
| `residue 5` | **S** | VMD's own 0-based count, not `resid`: refuse, "`resid 5`" |
| `name "C.*"` | **S** | the pattern is compared as text: nothing. Use a match (`valuesTest`, `QL/transpilers/helper.ts`) |
| `name CB CG` | **S** | W6 |
| `chain X`, `resname ATP` | X | wrongly, W6 |
| `protein and noh` | X | easy to add |

**Change**: a lane VMD-FIX beside WORDS-0 for the last table. The draft plans tests by counts (Decision 5) only with ChimeraX; an evaluator that counts by hand would have found all of these. The languages people use today come first.

## Should change

- **S1. Where a spec ends.** `color C red`, `transparency ligand :<5 50`, `color red`, `color :1 & red blue`: the draft has no rule. Src: the longest beginning that reads as a spec; a bare word only if it is a known selector; else the spec is empty and means everything.
  Spaces inside are allowed, so `distance /A:45@CA /A:60@CA` is **one** spec of two atoms: `distance`, `angle`, `torsion` split it by groups, in order.
- **S2. Shortened words** must be unique among **ChimeraX's** commands, not among our 40; else `s` or `co` runs something it is ambiguous for there. Keep the full name list as data (names only).
- **S3. Insertion codes and names.** `:52A` in Src is tried as number and code; a name such as `:5MC` does not read as one. Say: a number and one letter is a code **or** a residue of that name; both are taken. A name of digits only is `::name="276"`.
- **S4. `@@charge`** is a partial charge that ChimeraX assigns by a command. Mol\*'s is the formal one. Refuse it, or name the formal one. `@@num_alt_locs>1` and `@@display` are documented lines: refused by name.
- **S5. Attributes in the hierarchy**, `:asn@@bfactor>40`, and lists of tests with commas: say how they read.
- **S6. The memo.** `compileQuery` keeps a text unless a named selection was found in it (`SP/selection/reader.ts`). A text with an added word is kept, then a person saves a selection of that name, which is to win: the old meaning stays. Any text that
  asked for a name is not kept. Better: one order everywhere. An added word wins over a later selection, and saving under a composed word's name is refused, as `select b, …` is refused in PyMOL's dialect now.
- **S7. The error leads to the way out only for who catches it.** "`hint`, not in the Console": the agent building the app reads the Console, `ready` or `whatIsOn`, not the thrown object. Put the second sentence in all of them when the app is not a production build, or always:
  "'conserved' is not a word here. A page can add it: `words: [{ name: 'conserved', select: … }]`". It must be the shape itself, with the person's own name in it.
- **S8. A word added after parsing began**: "read at creation" is right; say what a page does then: make the view again. CDN-CALL's React example makes the view with `{}` and passes the spec by `update`, so `extensions` would come late (below, C5).
- **S9. Scene numbers and undo**: a number is part of the load's step and of the session; redo gives the same number. The console's own counter is an undo level already; moved to the scene it must stay one.
- **S10. The two examples that need 2.x of our API** (`exceptBy`, `merge`) leave the docs page with M11; keep one for those who want an expression.
- **S11. Write from the documentation.** ChimeraX's source has its own licence. It may settle a question, as here; its grammar is not copied.

## Contradictions with the siblings, ruled

| | languages.md | The sibling | Ruling |
| --- | --- | --- | --- |
| C1 | the command language "stays a lazy chunk beside the script" | CDN-CALL: inside the script; a chunk of the module | **CDN-CALL**. A second script carries a second plugin. Item 4 of "What is needed" is taken out |
| C2 | `run` throws with `diagnostics` | reports in its result | **the result**. A page's line typed by a visitor is not a mistake in code. It throws only for a wrong call (an unknown `language`). `ViewIssue` gains `at` and `hint`: it has only `code`, `message`, `where`, and would lose what S7 needs |
| C3 | `run('chimerax', text)`, `select(text, { language })` | `run(text, { language })`, `select(selector)` | the sibling's. A selector in another language is the text `chimerax: /A:45` |
| C4 | `defaultLanguage` for targets | `language` "for commands" | **one setting**: `createView`'s `language` sets both. Else `{ language: 'chimerax', focus: '/A:45' }` is an error in the first line anyone writes |
| C5 | words are composed at creation | `createView(el, {})`, then `update({ extensions })` | CDN-CALL: what the first `update` brings before the plugin is made counts (it is made a microtask later); after that it throws, "make the view with it" |
| C6 | ChimeraX selections "in the simple build too" (question 2) | the start has PyMOL's only | with `language: 'chimerax'`, in that chunk. The default viewer: yes, after its size is measured |
| C7 | `at.chain`, `at.resi`; own values by a function | `auth_asym_id`; own values by rows | the sibling's, M12 |
| C8 | needs exports `MolScriptBuilder`, `keywordExpression`, `mapSelection` | exports them | with M11 none is needed; `MolScriptBuilder` stays for expressions |
| C9 | three docs pages | ASK-TASKS: "one page, in this form" | one packaged page (the commands and `words`), the three on the site |
| C10 | `plugin.targets.vocabulary` | ASK-TASKS: "listed by the composition" | `vocabulary`; it says for commands that their list comes with the lazy chunk, since what is asked at the start has not loaded it |
| C11 | lanes WORDS-0, WORDS-OPEN | ASK-TASKS has a lane WORDS (descriptions) and ERRORS (a language missing) | rename ASK-TASKS' to DESCRIPTIONS. ERRORS owns "no such language here"; this work owns "no such word" |

## Cut or postpone

- **Cut**: prefix operators as a kind of word (`select: (selection, n) =>` later, if asked); `mapSelection`, `defineScriptCommand`, `keywordExpression`; `restyle`; `needs` in the tag beyond one issue; ChimeraX in v5's `Script` and MolViewSpec's union (nobody asked, and it breaks exhaustive `switch`es).
- **Postpone**: `replace: true` (a person can take another name; it makes one script mean two things); `lighting`, `graphics silhouettes`, `view name`, `rainbow`'s levels, `preset`, `coordset`, `torsion`; the Console's third dialect until the selections are compared with the program.
- **Keep small**: 30 commands and 12 IR additions are a guess of use. The first commands: `open`, `close`, `show`, `hide`, `cartoon`, `style`, `color`, `transparency`, `surface`, `select`, `name`, `view`, `label`, `delete`, `matchmaker`, `set bgColor`. The rest refused by name with a sentence.

**The first useful slice**, in order:
1. WORDS-0 with W1 to W8, VMD-FIX, and the reference evaluator over the PyMOL and VMD tables. No new API; every page gains.
2. `words` with `select` as text and `values` as rows, reaching commands too (M9 to M12). An agent can add what is missing before ChimeraX exists.
3. ChimeraX **selections**, with M1 to M5, behind the prefix `chimerax:`; the counts from the program before the page is public.
4. The sixteen commands; then `run` in `words`.

## Notes

- "Nothing removed, one changelog line" is not so: W5, W6, M8 and the clash rule change what texts mean. Each is an entry, W5 and M8 marked `[Breaking]`.
- Confirmed as written: `:<5` includes the reference and `:>5` is its complement; `:12:14@CA`; `sidechain` with CA and `sideonly` without; `name` read at each use, `name frozen` at once; `transparency` on surfaces only; `label`'s default; `#` as a comment only where a command starts;
  `NotApplied` without `targets`; the later keyword replacing the earlier in silence.
- Questions for the author, after this: 1 yes (with VMD-FIX); 2 after measuring; 3 no, the partition of M5; 4 yes; 5 yes, and with M3's four texts first. **New**: do `open` and `fetch` load the file as it is, or its assembly (M8)?
