# Command language: PyMOL, VMD and ChimeraX commands for Struct\*

`@molstar/command-language-extension`: people who know PyMOL, VMD or ChimeraX type the commands they know
(`show sticks, ligand`, `mol addrep top`, `color ligand byhetero`) in Struct\* (§11), and Mol\* does the same thing or
says plainly that it cannot. This spec is for working on the code; code comments cite it (`_spec §5.2`). Scope per
dialect: [pymol.md](pymol.md), [vmd.md](vmd.md), [chimerax.md](chimerax.md). Open items: [../TODO.md](../TODO.md).

## 1. Decisions

1. **An opt-in extension**, as Mol\*'s others: `apps/struct-viewer` composes it; `DefaultStructPluginSpec()` does not,
   and a plugin without it carries none of its code. Why: a way in some people want, not one every viewer needs.
2. **Two layers, one rule**: `src/language/` (tokenizers, command tables, the IR, diagnostics, completion, help) imports
   only `@molstar/core` and `@molstar/struct-query-language`, enforced by Biome (`biome.json`); `src/struct/` runs it on
   the plugin. Why: the language is tested without a viewer, and can become a package of its own if a second host is
   ever wanted.
3. **The host is the plugin's commands, not the engine**: every command runs through Struct\*'s commands, inside one
   `script.run` (its runs join its step, §11.1). Why: through them a script gets Undo, the log, the read policy and
   targets; an engine change outside them would break Undo.
4. **The person's words decide the dialect**: `pymol …`, `vmd …`, `chimerax …` in the command menu, `!` for the person's
   default. Every dialect compiles to one IR; what else differs is data of the dialect (`DialectFacts`: its files, its
   load line, its examples) or one of its functions (`DialectImpl`), never a test of its name elsewhere.
5. **Unsupported is an error, never a silent no-op** (§7): a command Mol\* cannot do the same way fails before anything
   runs, saying what it is and what to do instead; one that runs with a difference (an option ignored) says so in a
   warning or a note. What only adorns the picture (ChimeraX's `lighting`) is such a warning; what would leave another
   picture than the one asked for is the error. Why: one cosmetic line never loses a script its picture.
6. **A submission is one step, all or nothing** (§6).
7. **Faithful semantics**: PyMOL's per-atom show flags and VMD's numbered reps are kept on Mol\*'s component tree (§5.2,
   §5.3), so a script written for those programs ends in the scene its author expects.
8. **Synchronous rows**: the menu's rows parse each keystroke (`CommandMenuPrefix.items`) once the chunk is in; the
   stub's prefixes load it (§11.1). The language is small (tables and a color list).
9. **No MolViewSpec export here**: a separate piece of work, in `packages/struct/mvs`.

## 2. Layout

| Path                         | What                                                                                    |
| ---------------------------- | --------------------------------------------------------------------------------------- |
| `src/language/ir.ts`         | the command IR (§4)                                                                     |
| `src/language/script.ts`     | a submission: split, compile against the env, run on a host (§5); `ScriptHost`          |
| `src/language/env.ts`        | `ScriptEnv` (what names mean), `CompileState` (its working copy), `ScriptSession` (Tcl) |
| `src/language/selection.ts`  | selections: query-language with objects and named selections (§4.3)                     |
| `src/language/pymol/`        | tokenizer, argument binding, commands, settings, the unsupported list                   |
| `src/language/vmd/`          | Tcl words (§3.2), commands, styles and coloring methods, the unsupported list           |
| `src/language/chimerax/`     | a line, arguments by shape (§3.4), commands, what adorns and what is not supported      |
| `src/language/completion.ts` | completion (§8); `describe.ts`: one line per IR command (the menu's Run row)            |
| `src/struct-plugin.ts`       | Struct\*'s plugin part: the lazy extension's stub (§11.1)                               |
| `src/struct-viewer.tsx`      | Struct\*'s viewer part: the Console's rail tab (§11.2)                                  |
| `src/struct/`                | the Struct\* host, the console's model and view, the menu's prefixes (§11)              |

- **One table per dialect drives everything**: each command's name, signature (argument kinds), help, examples and
  `compile`. Parsing, completion, `help` and the scope tables read it; a test compiles every example and fails every
  listed unsupported command.
- **Changes outside**: query-language's `TranspileOptions.resolveName` (PyMOL objects and named selections); the model's
  `queryInSelection` complement of an empty selection (PyMOL's `not`).

## 3. Parsing

Hand-written tokenizers: every token keeps its place for diagnostics, and an unfinished line still reads (completion). A
selection argument goes to query-language as text; its error is placed on the argument.

### 3.1 PyMOL

`command arg, arg, key=value`: the first space or comma ends the name; commas at depth 0 (outside parentheses, brackets,
quotes) split arguments; `;` and newlines end a command; `#` starts a comment outside quotes; `\` before a newline joins
lines (blanked to spaces, so places stay). Keyword arguments bind by the signature's names; an argument PyMOL takes that
Mol\* ignores is a warning (`ignored`), one PyMOL does not take an error. `python … python end` is one unsupported
command.

### 3.2 VMD: a closed subset of Tcl

Tcl's word rules: `{…}` literal (nested), `"…"` and bare words substitute `$name`, `${name}` and `[…]`; `\` escapes; `;`
and newlines end a command; `#` at a command's start is a comment. Evaluated while compiling: `set`, `unset`, `$name`,
`[atomselect …]`, `[molinfo top]`, `puts`; atomselect handles' `num`, `text`, `molid`, `get`, `delete`. Tcl's control
flow and the rest fail `unsupported`: the console runs VMD commands one by one.

### 3.3 Scripts that run scripts

`@file.pml` and `load file.pml` (PyMOL), `source file.tcl` and `play file.vmd` (VMD), `open file.cxc` (ChimeraX) run a
script given with the submission (`ScriptEnv.scripts`: the texts of the script files among those given), compiled in
place with the same names: its commands take the include's place, their text named by the file, and its messages,
compile and runtime alike, name the file's line. A script that runs itself stops (8 deep at most). A file not given
fails `no-name`.

### 3.4 ChimeraX

Beta: written from ChimeraX's documentation, compared with the program by nobody yet; `help` says so.

- **A line**: `;` and newlines end a command. `#` starts a comment only where a command would start; after one it is a
  model, and `color #1 red # note` is an error with the line to write (`… red ; # note`). `~command` is the command's
  opposite. A name, an option and a keyword may be cut short: exact own, then an exact added word, then the one own word
  that begins so; several are an error that lists them. The commands not read count as names too, so a shortened one
  never means less than it does in ChimeraX.
- **Where a specification ends** has no sign, so it is the longest beginning with the shape of one (`specEnd`), which
  the selection language then reads. A whole keyword is a keyword first, then a specification, then a keyword cut short,
  in every command (`select C` is the carbons, `select cl` clears).
- **`#` with 3, 4, 6 or 8 digits**: in a color command, a trailing 6 or 8 (or 3 or 4 with a letter among them) is a
  color; elsewhere and before it a structure's number. `#888` after a specification is an error that says `#888888`.
  Why: `color #1 #800080` is a color, and nobody has 800,080 structures.
- **Numbers are the plugin's** (`scene.numberOf`): the ones its selections read; `open` prints the one it gave.
- **`open` shows the first assembly**, as every load here, where ChimeraX shows the file's coordinates: the printed line
  says it and gives `open 1abc coordinates`; `sym #1 assembly 1` and `~sym #1` go between them.
- **Said once a session**, where a command does nearly the same: the backbone's atoms beside a cartoon, what `view`
  leaves in front.
- **What only adorns warns, what would be another picture is refused** (`unsupported.ts`): `lighting`, `preset`, `stop`
  and a label's look are passed over; `size` or `surface cap` stop the script before it runs. Every refusal has a line
  that works, or says plainly that nothing here does it.
- **The last line said wins**, in every dialect: a theme (`color bychain`, `spectrum b`, a VMD rep's coloring) clears
  the color layers of its atoms and representations in its own step; the viewer's panel keeps a person's paint over a
  theme and says so (plugin › Layers).
- **A name** is one in any case, a word, and nothing the language reads already (an element, a color, a word for atoms
  or of a command): refused, saying which. One of no atoms is saved, with a warning. PyMOL's `sele` is what is selected
  in the viewer until a `select` saves one. A specification or a name with a space is read in quotes.
- **An image that cannot be made** (no view, no JPEG encoder in Node) is a warning that says what to write; the script
  goes on.
- **`style`** (`style` in the IR) changes the atoms drawn now and is kept for the others (`names.styles`), which
  `show … atoms` reads; an atom is drawn one way at a time. `surface` and `show … surfaces` cover the polymer of what is
  named, or what is named where it has none (`surface ligand`).
- **`color bfactor`, `byattribute`** go from the lowest value of the atoms to the highest, or over `range`; PyMOL's
  `spectrum b` with `minimum` and `maximum` is the same IR (`domain`). A theme colors whole components: said.
- **`name x spec`** is the atoms there are now, which the printed line says ("saved as these 22 atoms"); ChimeraX reads
  it anew at each use.
- **`delete`** closes whole structures and leaves out whole chains; a part of a chain is refused.
- **`matchmaker`** is the plugin's superposition by chains (plugin › Tools › Superposition) with `fit: 'pruned'`, as
  ChimeraX: the line names the two chains that align best, both RMSDs and the pairs.
- **`zoom 2 10` is 2 in all** and at once; `turn` is `turn y 90`.
- `show`, `hide` and `color` of a specification with no atoms: an error but for `hide`, which has nothing to do.
- `select up` goes from atoms to residues, chains and structures: the plugin has no level for a helix or a strand.

## 4. The IR

`ir.ts`: what to do in Mol\* terms, whoever typed it. JSON-safe (selections are MolQL), each command with its place and
text. One person's command may be several IR commands (`as` hides and shows; `util.cbag` colors per element), never the
reverse. Representations are the people's words (`sticks`, `mesh`, `tube`); the host maps them (`reps.ts`). Values are
the people's too: a `transparency` is how transparent (PyMOL's: 0 opaque, 1 fully), never an alpha; Struct\*'s host
gives it to the transparency layer as is. Why: an alpha read as an opacity by one host and as a transparency by another
inverts the person's value.

### 4.3 Selections: objects and names

- **Objects are structures.** A PyMOL text that names objects (`/1abc//A`, `1abc and chain A`) is compiled once per
  named object, its name meaning everything there and the others nothing, and once for `others` (every structure it
  names no part for). Each part is plain MolQL on one structure. Why: exact, serializable, no MolQL extension.
- **ChimeraX's objects are structures by number**: a command takes the ones its specification has atoms in (`Objects`),
  and one that takes whole structures (`close`, `sym`, `models`) refuses a part of one.
- **The names are the viewer's** (plugin › Selection › Named), one store: `select site, …` saves one, a selection saved
  in the viewer is a name here, `delete site` removes it for both. A name is the atoms it was when defined, inlined when
  used; within a text not yet run, the parts it has on the objects known by then (`fixedTo`). A name the selection
  language reads as its own word (`b`, the B-factor; `chain`) is refused when defined; one that only starts with such a
  word (`b2`, `both`) is a name.
- **A `select` is the atoms the text names** (`granularity: 'element'`), whatever level a click picks.
- **`chimerax: …` is a selection in every dialect** (quoted where the dialect splits at its signs): the plugin's own
  reading, its numbers the plugin's (`#1`), not VMD's molecule ids. Read once for its mistakes before anything runs,
  then on each object when the command runs (`Sel.live`), so a text may name what the script loads; VMD's stays in its
  molecule; it may use the Console's names. Without quotes, a comma or a `#1` after it in PyMOL's line is an error with
  the line to write, never the fewer atoms PyMOL's split leaves.
- **VMD selections are scoped to the command's molecule** (VMD's selections never name molecules).
- **An atom's number is one number wherever it stands**: VMD's `index` is the place in the file, from 0
  (`atom.src-index`), in a selection, `0/12`, `measure bond {12 15}` and what `$sel get index` prints; its `serial`, and
  PyMOL's `index` and `id` in a selection and a label, are the file's number.
- **Names come from the env**: object names (the state's, else the entry, lowercased, deduplicated) and VMD molecule ids
  (never reused) for every loaded structure, the names saved (`ScriptWords.names`), the top molecule.

### 4.5 Added words

The plugin's added words (its `_spec`, Targets › Added words) are in `ScriptEnv.words` (`struct/words.ts` makes it).

- **In a selection** both dialects read them, and PyMOL's also Mol\*'s keywords, last: a text selects the same here and
  as a target. A name one of them has cannot name a selection.
- **A command's name** is looked up after the dialect's own and before its list of what Mol\* does not do: that list is
  what an added command is for. One that the dialect has itself never runs, said once.
- **A command written as text** is compiled in its place as an included script is (its errors name it), in its own
  language, against a copy of the names; what it defines is then applied. `$name` is replaced before the text is read: a
  selection by a name bound to what it selected where it was typed, whatever the dialect; a number, a boolean or a color
  by its checked value; a text only inside quotes, refused if it could end them. Why: an argument is data; the text of a
  word is read once, with what it was given.
- **A function** is one IR command (`call`), run on the host: `commands.run` is the group's own, so its commands are in
  the one step and have the run's rights; a failed one is a warning even if the function does not look. The run's stop
  ends the call whatever the function does, and what it runs later is refused. The page's own plugin run in it would
  wait for itself: refused up to the function's first `await` (`runs.calls`), where nothing else can run, so it is known
  to be its; after that it looks like a press, and the log names the word the others wait for (10 s; the run's task says
  `waits for <word>` at once). One whose commands changed nothing makes no undo step. Functions run one another 16 deep
  at most.
- **A function's values** are another selection on each object (`Sel.live`): compiled again there when the command runs,
  so a text reads what the script loaded before it; a named selection keeps what it was when it was defined.
- **A word in the wrong place** says what it is: a command in a selection, a selection typed as a command.
- **A rep keeps what its selection compiled to** (`VmdRep.molql`): a word may go before the rep is made.

## 5. Execution

`runScript(host, text, dialect)`: split, compile every command against a working copy of the env (each command's names
visible to the next: `fetch 1cbs; select a, /1cbs//A`), run nothing if anything does not read, then run the commands in
order; the first failure stops. Selections are evaluated when their command runs (PyMOL's meaning).

### 5.2 PyMOL's show and hide on a tree of components

PyMOL keeps a show flag per atom per representation; Mol\* keeps components (selections) holding representations. The
tree is the truth, read at each command (`display.ts`): what every component of a structure shows, in the IR's types.

- `show T, X`: the console's component for T (one per structure and type, recorded in the state) grows by the atoms of X
  that no other component already shows as T (not drawn twice); it is made when there is none. A polymer type (cartoon,
  putty, tube, backbone) takes the polymer atoms of X only: PyMOL draws nothing for the rest, and Mol\* refuses such a
  representation on atoms with no polymer (`show cartoon` right after a load leaves the waters and the ligand).
- `hide T, X`: every component showing T loses X: in place when it shows only T (a preset's polymer keeps its name), or,
  when it shows other types too, it gives up its T representation and its atoms outside X move to the console's T
  component. The host removes a component left empty.
- `as T, X`: hide every type for X, then show T. `show everything` is refused (name a representation).
- `hide everything` and `as` also take X out of components showing what PyMOL has no word for (carbohydrate symbols).
- `cartoon putty|tube|automatic`: the atoms of X shown as cartoon-like move to the other type.

Why components, not transparency: hidden atoms leave the geometry (picking, bounds and framing ignore them, as in
PyMOL), and the tree reads as what the person made. The tree stays small: at most one console component per type per
structure.

### 5.3 VMD's reps

A molecule's reps are its components' representations in tree order, so a structure loaded any way has reps and Undo
keeps them in step. `mol addrep` adds a component of the rep's selection with one representation whose own params carry
the coloring and the material (`representation.update`: colorTheme, alpha). `mol mod*` change the selection
(`component.modify`), the type (the representation made again with the rep's coloring), the coloring or the material;
`mol delrep` removes the representation, or its component when it was the only one. A changed type or material keeps the
representation's other params (licorice stays licorice). A rep whose selection selects nothing fails (VMD would add an
empty rep and shift the indices); so does changing the selection or style of a rep that shares its component with others
(a preset's: they would change too, or move).

VMD's dialect loads with VMD's look (one rep: Lines of everything, VMD's Name colors, §11.1), so the usual
`mol delrep 0 top; mol addrep top` scripts end as in VMD. One palette (`colors.ts`) serves it and the commands.

## 6. Undo and failure

- One submission is one step: Undo (⌘Z, History) takes the whole submission back. Camera changes are view state, as
  everywhere in Struct\* (§11.1: a failure puts the camera back).
- Compile errors are all reported at once and nothing runs (`invalid`); a runtime failure stops the script and the
  runner restores the step's checkpoint (`failed`), naming the line.

## 7. Diagnostics

`Diagnostic { severity, code, message, hint?, at }`. Codes: `syntax`, `unknown-command` (the nearest by edit distance,
or the other dialect's: "mol is VMD's: type vmd mol …"), `unsupported` (a real command or option Mol\* does not do, with
what to do instead), `unsupported-argument` (an error when the result would differ, a warning or note when it only looks
different: `png …, ray=1`), `argument`, `selection` (the transpiler's message on the argument), `no-name`, `runtime` (an
operation's failure, with its hint).

## 8. Completion

`complete(text, dialect, env)`: the command word; then by the argument's kind (representations, colors, settings, enums,
files, molecules); in a selection the dialect's keywords, properties and operators (query-language's lists), the
session's names and objects, the added words with what they are, and after `chain` / `resn` the structures' chains and
ligands. Items say what they are (a kind, a detail; a named color its `rgb`). A completion edits the line
(`applyCompletion`); a PyMOL argument with more after it (not a selection, not the last) comes with its `, `, so the
next one's completions follow at once. Once the command's name is typed, `signature` is its usage with the argument
being typed (`active`). Help prints the tables' lines.

## 10. Tests

Quick lane: `src/language/_test` (tokenizers, every table example, every unsupported command, diagnostics, names and
objects, completion) and the Struct\* tests (§11.4: the example scripts, `src/examples.ts`, through the console's
model). No network.

## 11. Struct\*

The same language on Struct\* (the plugin's `_spec` › Extensions; the viewer's › Places): `src/struct-plugin.ts` and
`src/struct-viewer.tsx`, `src/struct/` beside them; imports only core, io, model, graphics, query-language and the
Struct\* packages (Biome).

### 11.1 The plugin part

- **Lazy** (plugin › Extensions › Lazy): the stub (`CommandLanguage`, eager, `src/struct/stub.ts`) declares `script.run`
  (its effect only: its params' shape and check come with the chunk, so the app's start carries none of their words; the
  prefixes type it before the load), `script.open`, `script.names`, the formats `pymol-script` (`.pml`), `vmd-script`
  (`.tcl`, `.vmd`) and `chimerax-script` (`.cxc`), whose command is `script.open`, and the menu prefixes `pymol `,
  `vmd `, `chimerax `, `!`; the rest is its chunk. Why lazy (§1.8): the stub's prefixes are the menu's from the start
  (typing one loads it, its rows as it lands), so the menu loses nothing and the app's start carries the stub only.
- **The compile target is the plugin's commands**, never the engine: the IR (§4) runs through `component.*`,
  `representation.*` (types and themes registered on demand through the look's registry), `selection.*`,
  `measurement.*`, `camera.*`, `canvas.set`, `contents.set-visibility`, `superposition.*`, `trajectory.*`,
  `data.load-*`, `structure.remove`, `scene.set-visibility`, `export.image` (`src/struct/host.ts`, `display.ts` for
  PyMOL's flags §5.2, `vmd.ts` for VMD's reps §5.3). The engine hook reads the tree (components and representations in
  tree order) and registers the representation types the dialects name that the composition lacks; it writes nothing.
  The commands a run composes are derived into the scene as they are made (`deriveNow`), so the next names them.
- **`script.run { dialect, source, files? }`** (effect `commit`): its `check` compiles the whole text against the scene
  and refuses it with every error, one line each, before anything runs (`invalid`, `command-language.invalid`, EC-228);
  a lone `undo`/`redo` is refused (the Console runs `history.*` for it). Its run is one `group` joined by its own signal
  (one step, labelled `PyMOL: <first line>`); a runtime failure throws inside it, the group restores what ran, and the
  failure names its line and says the lines before were undone (`failed`, `command-language.failed`, `data`: the
  outputs, the count run, the diagnostics). Its inner runs are quiet: the submission says what it did.
- **A failure leaves the camera** where it was: the text's is a value, given to the canvas at its end (§12, The camera),
  and what an image or an added function moved before is put back. The run goes back to the document it began with
  itself (`takenBack`, a mark), before the canvas is let go: the runner does so only after the run, and the canvas would
  frame what comes back. A line the group stopped (its run aborted by a read the scope refused) says the group's reason,
  not "Aborted.".
- **An image is made at its place and given out after the step** (`png`, `save`, `render`): `export.image` runs in the
  group, so it is of the scene and the camera the lines before left, and a camera move that another move or an image
  follows is done at once (`compileScript`). `script.run`'s `files` hold the images; a browser downloads them once the
  group committed, so a script that fails gives none. Whether one can be made is asked first, beside the group (a dry
  run: a group ends with its first failed run): one that cannot, for want of a view or from a link (plugin › Commands ›
  Links), is a warning, the step kept. A width or a height alone takes the view's shape.
- **What names mean** (`src/struct/names.ts`, `plugin.models.ext['command-language'].names`): object names, molecule
  ids, the top molecule, VMD's rep defaults, the console's components: the checkpoint level `command-language.names`
  (added at the loaded part's `init`), so a step's Undo and a failed run put them back with the scene; `session.clear`
  empties them. Why: a name Undo left would resolve to what the step made. Tcl variables are the console's session, as
  in VMD (not undone).
- **What it loads is read before the lane** (`src/struct/ahead.ts`, `before`; plugin › Commands › Runner): nothing else
  waits for a download. The run's own scope judges it; what could not be read the load asks for itself, and says why. An
  entry whose address is in an index (AlphaFold DB) is read in the step.
- **A view the text sets is not framed over**: a load in a text with a camera command says `setsCamera` (plugin ›
  Loading). Why: `fetch 1cbs; zoom resn REA` ended at the whole structure.
- **`script.open { file | data }`** (effect `view`): a script given by Open files or a drop (the dispatcher hands a
  script to its format's command: plugin › Loading › Opening files) goes to the Console's composer as a chip and opens
  the Console where a viewer has one; nothing runs until Enter (EC-289).
- **VMD's look**: a VMD load replaces the structure's components with one rep, Lines of everything, VMD's Name colors,
  in the run's step.

### 11.2 The Console

`ConsoleModel` (`src/struct/console-model.ts`, DOM-free, the plugin part's model) and `ConsoleView`
(`src/struct/console-view.tsx`, a chunk; `@molstar/ui/dom` and ui's components, its own CSS layout only): the rail tab
`command-language.tab.console` (at the top with the views: the rail's `strip`, after the viewer's own, never at the foot
with History, Settings and Help: a tool to work with, as the views are; narrow, not in the compact bar but under its
More, `compactBar: false`; always shown; named "PyMOL / VMD / ChimeraX console": "Console" alone reads as a log).

- The bar: the dialect (a `Segmented` of its names; while it is ChimeraX the Scene's rows show the structures' numbers:
  plugin › Scene › Numbers), Import and Clear as icons (Clear greyed "Nothing to clear").
- The transcript: each submission's status mark, dialect, command (wrapped when it failed), time, what it said (did,
  values in a well, warnings and errors with their hints), Edit for a typed line; empty: one muted line and the
  dialect's examples (a press fills the field, nothing runs). Compact: the last entry only. It keeps
  `ConsoleDefaults.maxEntries` (500, a `ConsoleModelOptions` override); past it the oldest go and a muted first line
  says how many ("… N earlier entries cleared", until Clear). A run's end sets its entry's own `result` state, so it
  copies no transcript; a push copies at most the cap. Why: a long session's transcript stays bounded, its updates
  cheap. A command here and a completion's name are code, so cut by the browser at any character, not after a word (ui's
  styles §10): the tip has them whole. The transcript and the card scroll in a `ScrollArea`. (The plugin's config has no
  extension areas, so the default is the extension's.)
- The composer (`ViewToolbar` with a field of two to eight lines, then it scrolls; the field is the same node as it
  grows, so the focus stays): the files given with it as chips until Enter; Run, greyed with its reason (empty, or the
  line does not read). The live line, one row: the keys while the field is empty, else "Enter will …" or the first
  error. Enter on a line that does not read keeps it and runs nothing; a script's errors are all said in its entry.
- The card over the composer (the field and the live line never move): the usage of the command typed with the argument
  in bold and its summary, then the completions (a color's swatch); ↑ ↓ move in it, Tab or Enter take one, Esc closes it
  until the next keystroke, Mod+I lists every command on the empty field; with no card, ↑ ↓ walk the history (the plugin
  session's, 200 lines). A drop on the tab adds chips.
- A run here is quiet: no toast (the transcript says it); the menu's runs are not in the transcript. It is still in the
  plugin's one log (reporting › One log): a failed run is the runner's entry; a submission refused before it runs (a
  script's lines that do not read, a file not given, `script.run`'s `check`) the console writes
  (`ConsoleModelOptions.log`, an error, source `script`), since a quiet run reaches no status line. A typed line that
  does not read is no submission: Enter keeps it at the field and runs nothing, so nothing is logged (a check at the
  field, as a form's).
- Its steps say what was done in the person's words: a target the console compiles carries the selection as written
  (`Target.label`: "Color resn REA red", "Show chain A as ball & stick"; plugin › History › Step labels).

### 11.3 The menu's prefixes

`src/struct/prefixes.ts`, the loaded part's `menu.prefixes`: `pymol `, `vmd `, `chimerax `, `!`. A line's rows: what
Enter will do (the run row, its warnings as its detail) or the first error with its hint (a row that keeps the menu
open), then completions that edit the line. `!` with no default dialect offers "Read ! as PyMOL", "… VMD" and "…
ChimeraX"; once chosen (for the session), its last rows are the others. `?` lists the prefixes (ui's help).

### 11.4 Tests

`src/_test/struct-plugin.test.ts` (every example script through the console's model, a submission as one step and its
Undo, every error before anything runs, a runtime failure's rollback (a load line, a selection and a name, the camera,
an abort, a file origin), the names undone with the step, the run's scope, VMD's look, a script file to the composer),
`chimerax-commands.test.ts` (ChimeraX's commands, by what each leaves in the scene), `chimerax-figures.test.ts` (whole
scripts as people and agents write them, images on a stand-in view), `struct-console.test.tsx` (the view in jsdom: each
state and key), `struct-menu.test.tsx` (the prefixes before and after the load, `!`, `?`); the app's composition in
`apps/struct-viewer` (`compose.test.ts`).

## 12. A script is a page's scene

`pymol(text, { files?, words? })`, `vmd`, `chimerax`: frozen values, one of them a whole scene for
`@molstar/struct-viewer/mount`'s `createMount` (plugin › Loading › A scene in a page). `/scripts`
(`src/struct/scripts.ts`) has the values, the spec `Scripts` and `run`, and imports no value of another package: the
languages come with the first scene. `/mount` composes a `mount` of them beside MolViewSpec.

- **`script.show`** (`src/struct/scene/show.ts`), a command of a scene's plugin alone (no app lists it): the text as the
  whole scene, in one group, `unrecorded` (plugin › History, Outside it). Its `check` compiles the text as from an empty
  scene, so every error is said, each an issue with its line, before anything runs. A failure leaves the picture there
  was.
- **What an update runs**, by the commands as the language splits them (spaces and comments are none):

  | The text now                                | What runs                                                      |
  | ------------------------------------------- | -------------------------------------------------------------- |
  | the same commands                           | nothing                                                        |
  | more at its end                             | those, on the scene as it is: what a person did stays          |
  | another command after the last load         | what follows the last load, from the scene as it was then      |
  | else (a load, the language, a file, a word) | all of it, from the scene as the page had it before any script |

  The last two go back to a checkpoint mark (plugin › Commands › Checkpoint, Marks), `loaded` or `start`: nothing is
  read again. Two names take turns for `loaded`, so a run that fails leaves the valid one. What a person did is then
  gone, said once as a hint with the line that changed. Why no merge: a line may name what a person removed, and a text
  has no names for its lines' results. A line added that fails on what a person changed (it names a structure they
  closed) runs the whole instead.

- **What of the text the scene has** is a checkpoint level (`command-language.shown`): after an undo or a redo the mount
  shows the text again (`restored`), and what is missing runs. So a person's undo takes back the person's act alone.
- **The camera** (`src/struct/aims.ts`, `views.ts`) is a value: a view (position, target, up, radius) made of the one
  before by each load and each camera command, from the scene as it is at that line, with no canvas and no frame. Why: a
  canvas has frames, resets and a person of its own, and moves replayed on it met all three.
  - Each is an **aim**, resolved at every run, so one that selects nothing fails as in a fresh mount: its key is what it
    comes to (the atoms' place and number, the margin, the angle, the projection; a load's the entry or the file's bytes
    and where the structures are), not how it is written. The same aims keep the views they had.
  - **The canvas is given the last view once**, after the run (`running.ts`, `LiveCamera.put`), and only where the aims
    are not those it was given last (`ShownModel.given`: outside the checkpoint, as the camera is, so an undo adds no
    turn up). Else the camera is not written: it is where a person has it. Theirs is never where the text goes on from.
  - **A load frames all the structures**, whatever is drawn of them, until a command says the view: a new color or style
    is no new view. `zoom` alone frames what is drawn.
  - The canvas's own resets wait while a text runs (`LiveCamera.hold`), a failed one's rollback too. A page's text moves
    the camera at once: it may draw no frame. With no canvas the view is the pending one, which a canvas attached later
    takes.
  - An added function moves the real camera, from the text's view: where it leaves it is an aim too, a glide at its end.
    Its key is its name and its arguments, a selection's by its text and its atoms. Given before, it keeps its aim also
    where the camera is there already.
  - `script.run` makes its camera so too, from the view's own, given at its end or before an image (in the viewer the
    last move glides); its loads frame only where the scene was empty and, in the viewer, the text says a view. A page's
    `run` holds the canvas's resets always, as an update does: without a camera line the camera stays. The viewer's
    without one leaves them to the canvas.
- **A newer update** ends an older one still reading (`overtaken`); one that does not read leaves it alone (a text being
  typed). A page's scripts on one view, `run`'s too, take turns as it called them.
- **Rights**: the text reads as a file; the page's `readAs` says more, never more than a page opened by its address
  (`origin: 'url'`), which also adds no command of its own (`words` with `run`). `load` of a name not among `files` is
  that file beside the page (`ScriptEnv.folder`), judged as any address.
- **A named selection only names**: PyMOL's `select x, …` in a page's text (a scene's or `run`'s: `ScriptEnv.folder` is
  set) saves the name and selects nothing, for the selection is drawn over the colors and a page has the name to use it
  by. What is selected stays. `select …` with no name, `select sele, …`, `enable x`, `enable=1` and ChimeraX's `select`
  do select; `deselect` and `select clear` clear that and keep the names. A name given anew takes the selection along to
  its new atoms where it is what is enabled (`ScriptNames.enabled`), as PyMOL does; not once a person selected something
  else. What the text selected before its last load is kept with that load's place (`Shown.selection`) and selected
  again when an update goes back there, as no checkpoint has it. `disable x` and `delete x` clear it there alone.
  ChimeraX's selection is the atoms selected then, and VMD has none. In the viewer `select x, …` selects too, as in
  PyMOL.
- **Refusals say what a page can do** (`src/struct/scene/given.ts`, `CompileState.noFile`): a file is given with
  `files: [{ name, data }]`; one not beside the page names the address it was looked for at, read once (`withFailed`); a
  path of the reader's disk (`file:`, a drive, `~`, `/Users/…`, `/Volumes/…`, `/home/…`) is asked of no server, since it
  may hold a person's name; `/media/`, `/mnt/`, `/tmp/`, `/data/` and `/private/` are a site's as well: asked of it, and
  where it has none the hint names Open files and a drop too in a viewer, and in a page says that it cannot read its
  reader's disk; a page with no folder (`about:blank`, `blob:`) is named; an address a file may not read says
  `{ readAs: 'host' }`, as a document's load does. No sentence of an app's panels or menus, nor a load option a text has
  no word for. How a word is added is said only where no known one is near.
- **`run(view, script, { readAs?, signal? })`** (`src/struct/scene/run.ts`): `script.run` on what a view shows, a step
  of the history; never rejects. `readAs: 'host'` is the page's own code speaking of its own text, whatever the view's
  is; `update` never reads as more than the view does. Its images are `files`, none downloaded. A view of another scene
  gets the language (`plugin.extensions.mount`). In a scene `png` and `save` make nothing and warn: a text shown at each
  keystroke would make a file each time.
- **`describe()`**: a structure's name, molecule or number in the script; the language, the number of commands, the
  names it saved. What a line warned of is an issue, a hint.

Tests: `src/_test/scene.test.ts` (the table, failures, undo, the camera), `grown.test.ts` (scripts written line by line
and with one line changed are the scene of their text), `camera.test.ts` (and `camera.browser.mjs`, by hand: the camera
on a real canvas, with frames and with none), `run.test.ts` (runs, files, rights), `refusals.test.ts`, over the real
asset manager and a stand-in `fetch` (`page.ts`).
