# Review: ask and tasks

Of `drafts/ask-and-tasks.md`, against the code of 2026-12-24 and the two siblings. **Run**: a Node script over the packages' `lib/`
(1CBS from `data/examples/`; `lib/` is slightly older than the sources, which others are changing). **Read**: the source. **Web**: the page named.

**Verdict**: not ready for Gate 1. The two asks are right in kind and wrong in place: an agent in a page cannot call them. The evals
cannot answer the author's first question, and nothing in the design would change that answer. The map sends its first row's reader to
commands that row's plugin does not have. Six must-changes.

## Must change

### M1. The author's goal has no lever and no valid measurement
The author wants Mol\* reached for *unprompted*. An agent that has not installed a package has not read its README's index, `skills/`,
`llms.txt`, `reference/` or `whatIsOn`. So the arms "with" and "without" are the **same condition** for the choice in tasks 1, 4, 6 and 12, up to the
install; any difference there is noise. The draft half says so ("no arm can show…") and still lists "is it Mol\*" as what decides task 1.

- `--bare` gives the agent shell, read and edit only, and no list of skills (Web: Claude Code, "Run Claude Code programmatically"). It has no web
  search, so the runner removes the one other way our pages could be found. It also cannot leave a dev server running in the background.
- Tasks 1, 4, 6 and 12 at 3 runs are 12 runs a model: a rate within ±28 points. Too few to say anything about choice.

**Change**: split the measurement.
1. **CHOICE**, a new cheap probe: 10 wordings (5 structure, 3 sequence, 2 both) × 3 in each of two settings (60 short runs), stopped at the first library written, installed or
   imported, or the first own renderer. The settings: no search; with search on the live web (not the stand-in). Reported as a table of libraries
   chosen, never as a pass rate, and never compared between arms.
2. **BUILD**, the tasks, which measure what happens once Mol\* is there. `whatIsOn`, guides and errors are judged only here.
3. Add a lane **FOUND** (small, early): what an agent can meet *before* install. The npm `description` and `keywords` (no package has `keywords` today,
   read); the README of `molstar`, the name agents know; a public page a need, titled in a person's words; whole pages that run as copied.
   Say plainly that a model's memory changes with its next training, not at our gate.

### M2. The asks cannot be called where the draft says they are
"In a page: the same line from the browser's console." Not so: `whatIsOn` is an export of `@molstar/struct-plugin/ask`, "not in the start". In a
bundled page the console has no import of it; with the CDN's script it is not a global either. `element[Symbol.for('molstar.app')]` gives an app,
not the function, and nobody guesses that expression. It also says only "what created it", which may be a `StructPlugin`, a `StructCanvas`, a viewer
host, a `SeqViewer` or CDN-CALL's `View`, each with another shape.

**Change**:
- A method on each: `plugin.describe(options?): Promise<string>`, the same on `SeqViewer` and `View`. It imports its code when called, so the start
  carries a few lines. It is found by completion, by the types and by printing the object, which a separate entry is not.
- The element holds one documented property, `element.molstar`, always `{ version, describe(options?), app }`, removed by `dispose`. The element also gets
  `data-molstar="<version>"`: an agent reading the DOM sees it, and it needs no guide.
- In Node: `await plugin.describe()`. Same words, no second import.

### M3. `whatIsOn` as drafted does not notice the wrong pictures that matter
Run, default spec: `scene.describe` was the same, line for line, before and after `representation.color` (ligand red) and
`representation.color-by` (element). A style layer is no node of the scene, so "`scene.describe` is what `whatIsOn` prints under `shown`" would miss every color the
agent just asked for. "Every fact has a model today… Nothing new is kept" is wrong three ways:

| The draft's line | Today |
|---|---|
| "3 of 3 representations drawn" | `CanvasStatus` is `none`, `making`, `ready` or `failed` (`engine/views.ts:35`); no count of what was drawn was found |
| "the last failure of each command, until it succeeds or the next open" | `issues` holds issues of the open, not runs' failures; those are log lines, bounded (`reporting/log.ts`). New state |
| `selected`, `focused` | absent in the minimal spec: neither model is composed (run) |

**Change**: the text must answer these, or say "not known":

| Wrong picture | The line that shows it |
|---|---|
| nothing visible | drawn objects and those hidden, empty or fully transparent, each with its cause |
| camera inside, or looking away | the visible bounding sphere against the camera: "camera: 38 Å from the middle, all in view" / "inside the structure" / "nothing in view". `boundingSphereVisible` is at hand (`features/camera/index.ts:183`) |
| all one color | the number of colors a theme gives: "by chain: 1 color (1 chain)". True of 1CBS, the draft's own example, which reads as if all were well |
| the wrong chain colored | each layer: the text as given, **what it resolved to**, color: "red: `chain A and resi 45-60` → A 45–60, 16 residues". A layer of 0 atoms is a warning |
| the wrong assembly, one of many models | "assembly 1 of 2", "model 1 of 20" |
| behind the page, bad taste | not known: "look at it" |

A missing part prints "selection: not composed", never nothing. Test each row with a scene made wrong on purpose; those scenes are also the judge's broken answers.

### M4. The map's rows do not work with the map's first row
Row 1 gives `createStructCanvas`, the minimal spec: 89 commands. Run there, "No command": `focus.set`, `measurement.list`, `superposition.list`, `clipping.list`,
`trajectory.get`, `data.load-volume`, `snapshot.next`, `data.load-mvs`. The map says "default composition" in one row only. An agent takes row 1, then row 11, and is stuck,
with the error that names nothing (the draft's own point 6).

**Change**: a column **Needs**: `canvas`, `default spec`, or the package to add. Generate it: a test runs `commands.get(id)` on both compositions. Rows found wrong:

| Row | Finding | Write |
|---|---|---|
| read … SDF, MOL2, XYZ | minimal reads mmCIF, PDB, GRO only; `sdf` answers `struct.data.unknown-format` (run). The rest come with the trajectory feature (`features/trajectory/formats.ts`) | default spec |
| an entry … PubChem | its entry is an SDF, so not in the canvas alone | default spec |
| contacts: `@molstar/interactions-extension` | no Struct\* entry: "for plugin authors", a v5-style extension (read) | `focus.set` only; the package is for v5-style plugins |
| orbitals: `@molstar/alpha-orbitals-extension` | the same: no `struct-plugin` file | mark it, or drop it |
| a 3D-print file (GLB, OBJ) | also STL and USDZ (`geo-export/src/struct.ts`); STL is the one for printing | all four |
| confidence, themes | right package; without it B-factor coloring is the trap task 8 tests | say why |
| tracks from GFF3, BED, VCF, bigWig, GenBank | the runtimes exist, but the default Seq\* spec registers `SeqRuntime` and `RecordsRuntime` only (`seq/viewer/src/default-spec.ts:53`) | "add the runtime to `registry`", with the line |
| `createSeqSpec` | from `@molstar/seq-viewer/headless` or `@molstar/seq-core/lang`, not the root (read) | give the import |
| own values | the draft's gap is real; the MolViewSpec way needs the values at an address | drop once `colors[].rows` exists |
| a structure in a page | CDN-CALL's `createView` is the answer (C1) | first row |

**Missing needs**, each common in requests: a label or tooltip on a residue (`measurement.add-label`, `hover.set`); a legend (`representation.set-legend`); hide water, show only one chain
(`component.*`, `scene.set-visibility`); transparent surface with sticks inside (`representation.add-layer`); background and dark mode; spin (`camera.spin`); an NMR ensemble or several models at once;
color a surface by a map (`volume.color-from`); a mutation shown; **numbers without a picture** (count, distance, contacts, RMSD, buried area), which
task 11 asks for and only "no page: read, compute" hints at; converting between formats (the CLI). Name the last as "not done" if there is no public way.

### M5. The run environment leaks, and the key is exposed
- "The model's key and nothing else… nothing private is there to leak." The key is there, in the environment of generated code and of every package's install script, with egress to
  a registry that passes the rest on. **Change**: the key stays outside; the proxy adds it to requests to the model's host. A key for this work alone, with a spending limit.
  The *judge* also runs generated code: same container rules, no key, no network but the recorded answers. The draft isolates only the agent.
- The proxy passes on "any other library" and must break TLS for the CDN's name. State that the certificate exists in that container only.
- **Hints in the environment**: serve the real registry's list for `molstar` with v6 added, not v6 alone; an agent that writes `molstar@5.14.0` must get
  5.14.0, or a working 5.x answer is scored as broken. The folder, container, hosts and certificate must not have "molstar", "struct" or "seq" in their names. Search a run's first
  output for these words, as a check. Task 9's request says "the viewer you made": fine, since Mol\* is installed there.
- **Published results**: `results/*.json` go into the repository, which is public. Scores and versions only; no text from a run.

### M6. Several tasks cannot be judged as written
| Task | Problem | Change |
|---|---|---|
| 3 | "the protein" is never named; given are an app and `variants.json` | give the structure file or its id |
| 6 | "on a chain with a gap and an insertion code", but the agent picks the entry | give the file |
| 7 | a CSV and no structure | give both |
| 10 | "three files", the third is "an element of no height" | two files and one page fault. CDN-CALL gives such an element 320 px, so with `createView` the fault is gone (C2): use a selection of nothing |
| 12 | "the extension is used" fails a right answer by `createView({ language: 'pymol' })` | judge the behaviour only |
| 4 | "nothing but a FASTA and a table" counted among those given nothing | say it is given |
| 1 | "S: 40 lines" can be met by one long line | drop S as a pass; report it |

**The judge favours us.** With Mol\*, D is read from `whatIsOn`, code of ours that is itself under test; with another library, D "is left to an eye". So a wrong Mol\* picture passes
when our text is wrong, and the arms are scored by different rulers. **Change**: D is judged the same way for all, by a mouse and the pixels: hover a
known place, look for the residue in the page; compare the picture with a reference by regions of color. `whatIsOn` is a second reading, and a disagreement with the
first is a bug in `whatIsOn`, reported as such. Good looks: a blind side-by-side choice between two results of one request, by two people. A 1 to 5 score by one person
who can recognise Mol\*'s look is not blind.

## Should change

### S1. Two asks: one function, two questions
They are two things: one is static and long, one is live and short. But two invented names double what must be found. An agent guesses `describe`, `state`, `help`. **Change**:
`describe()` is what is on; `describe({ can: true })`, `{ can: 'camera.orient' }`, `{ can: 'distance' }` what there is (an id, an area, else a search; the draft's `of` and `find` merge).
The first ends with one line: "294 commands: `describe({ can: true })`". One finds the other.

### S2. Leaks in the text
- `from https://…` and "the text given" in `failed` are what an agent pastes into a chat, a test or an issue. The plugin's rule exists: `redactText` (`security/text.ts:83`,
  `security.md` › Redaction). Say it applies to the text **and** to `as: 'data'`, where the rule keeps the whole location in an issue's detail. Never the arguments of a data
  load: they are the person's file.
- A path can hold a token too, and a file name can be a patient's. A name is kept (it is on the screen); a URL is shown as host and last segment.
- Labels come from files and go to a model: quoted and cut as `quoteText` does, on one line. A test with a title that reads as an instruction.

### S3. Names in place of refs contradict the code
Decision 3 has commands accept `1CBS/Polymer`. `sceneDisplayLabels` says of "1CBS (2)": "Computed, never stored, never used to address" (`models/scene-labels.ts:14`): close the
first and the second changes name. **Change**: print the scene number LANGUAGES gives at load and never reuses while anything is open (`#1`), and let that address a structure. No label paths.
No spec change by the way.

### S4. The claims, checked
| Claim | Result |
|---|---|
| 1, 2, 3: 294 and 89 commands, 194 kB and 100 kB, 272 of 294 and 584 of 634 with no description | right (run). Minimal: 82 of 89 and 196 of 234 |
| 4: `scene.describe` holds random refs | right; worse, it holds no color (M3) |
| 5: PyMOL's text refused by the canvas | right, and worse for **one word**: `organic` or `solvent` is read as MolScript *without an error*, then a color run fails with "Cannot destructure property 'unitMap'…" (run). ERRORS lists only the loud case: add the silent one |
| 6: an unknown command names nothing | right (run). `nearest()` exists, in `struct/viewer/src/spec-check.ts`; move it to ui, not a copy |
| 7: a failed read hides its reason | right, and in two places: the *result* says `reason: 'nothing was read'` too. Mend both; `StructIssue` has no `detail` field, so its type grows |
| 8: the history holds no commands | right |
| 9: Seq\* has no catalogue | right |
| 11: no Seq\* example | right for `examples/`; `packages/seq/examples` is private but has a dozen views to take from |
| "about 50,000 tokens" | 4 characters a token is generous for JSON: likely more. The conclusion holds |
| coloring by a PyMOL selection | fails in the built `lib/`; the working tree's `layers.ts` has a mend (`heldSelect`). Wait for it before the first run, or tasks 7 and 12 measure that bug |

### S5. What the numbers can claim
- ±16 points for 36 runs is right at 50 %, if runs were independent. They are 3 of each of 12 tasks, so the real spread is wider.
- Two arms of 36: a true gain of 25 points is detected about **half** the time (standard error of the difference 12 points). "Clearly better is 25" is a coin toss as a test.
- The comparison mixes causes: "first, without" runs before CALL, ERRORS and ASK; Gate 2 "with" runs after them. A gain says "the work helped", never "the guides helped".

**Change**: Gate 2 has both arms on the *same* packages, and tasks are compared in pairs. Claim only what was seen: counts of causes ("rebuilt a parser: 7 of 36, then 1"). Fix the
pass rule before the first run. Fewer tasks, more runs: 6 tasks × 6 tells more than 12 × 3 at the same cost. The model and agent versions are pinned for both arms and run
the same day.

### S6. Cost is not stated
The plan as written is 4 + 72 + 72 + 144 runs and 6 to 12 a lane: over 300, while question 3 asks the author for "about 72". **Change**: ask for the total. Record the cost of each pilot run,
multiply, and give the author that figure before anything more runs. Cap each run by budget and time, and count a capped run as a failure with its own cause.

### S7. Ten pages are too many before one is known to help
What agents open, by evidence:
- **Skills in `node_modules` are not discovered by themselves.** Claude Code lists `.claude/skills/` in the project, the person's home and plugins; `node_modules` is not among them
  (Web: Claude Code, "Skills"). The Agent Skills specification defines the file and names no place in a package (Web: agentskills.io/specification).
- TanStack Intent reads `node_modules/<package>/skills/<name>/SKILL.md`, but only after a person runs its `install`, which writes into `AGENTS.md` (Web: tanstack.com/intent, Overview).
- Next.js ships plain docs, not skills, for knowledge ("Framework knowledge comes from the bundled docs, not from Skills"), and makes them found by a block in the project's
  `AGENTS.md` that `next dev` writes (Web: nextjs.org, "AI Coding Agents"). Vercel's 100 % was **that block**. The plan rightly forbids writing it, so the draft may not take that number as
  support for a README index: an index in a README is not "always in context". Vercel gives no sample size either.

**Change**: ship three texts first: the README's first screen (the shortest code, `describe`, the map's top fifteen rows), one `molstar-start` with the whole map, one `molstar-select`. Every other page
must be earned by a cause seen in the logs. Keep the `skills/` path, since the format costs nothing, but drop `llms.txt` from the package: the README is the same index, and it is the
site's file by convention. One paste line for the project's `AGENTS.md` stays in the README.

**What makes the first answer right with nothing read**, in order: `createView('app', { structure: '1cbs' })` works as guessed; types with an example on the function an editor or `grep` hits first (every
`.d.ts` beginning with a pointer); errors that name what to write; an element with no height that still draws; `describe` on the object. Put these lanes before GUIDES' pages.

### S8. Drift checks
| Check | Ruling |
|---|---|
| code block is its file's text, `--write` | keep |
| names in the prose exist | keep for backticked command ids and imports; **not** every backticked word: false alarms teach people to ignore it |
| `reference/` is current | **change**: generate it at `pack`, not in git. Checked in, it is a conflict in every parallel branch that adds a command, and it tests nothing the command's own code does not say |
| every package, entry, part and area is on the map or in `guides-left-out.json` | **cut to** packages and command areas. `@molstar/struct-plugin` alone has some forty entries, more than a dozen "without a contract": people would fill the left-out list unread, the draft's own fear |
| sizes | a warning, not a failure |
| `whatIsOn`'s text in pages is the example's print | keep, one page only; else each better word breaks ten |
| packed files present | keep |
| **missing**: each map row's *Needs* (M4) | add: the one that would have caught this draft's errors |

### S9. WORDS
272 sentences written by an agent in a row are the likeliest poor text in the work. **Change**: only the commands the first runs' logs show used wrongly, and the arguments before the commands:
an agent fails on `target`'s and `params`' form, not on "Reset the camera".

## Contradictions with the siblings, and rulings

| # | Contradiction | Ruling |
|---|---|---|
| C1 | ASK's map and pages start from `createStructCanvas` and live in `@molstar/struct-viewer`; CDN-CALL makes `@molstar/view` the simple call | `@molstar/view`'s README is the front door and holds the map; struct-viewer's and seq-viewer's point to it. `createStructCanvas` is the second row |
| C2 | a canvas of no height: a fault to report here, given 320 px there | CDN-CALL's is right; `describe` says "320 px, the default"; task 10 changes |
| C3 | examples: `seq-in-page`, `struct-with-sequence`, `struct-own-values` here, `examples/view-*` there | `view-*` only. Of this draft's five keep `struct-node`; `struct-ask` is a test |
| C4 | site pages: `v6/guides/` generated here; `start/in-a-page.md`, `library/simple-call.md` there; three more in LANGUAGES | one page a subject, at the siblings' addresses. A packaged page is made from the site's page, not the other way; `pymol-selections.md` stays where it is and needs no redirect |
| C5 | the legend: CDN-CALL leaves it out "to be seen in the tasks", task 7 demands it | the task keeps it; do not teach a hand-made one before the first run says what agents do |
| C6 | `run`: throws (LANGUAGES), reports in its result (CDN-CALL) | the result; `describe`'s `failed` reads the same issue |
| C7 | the words a composition reads: "the target reader" here, `plugin.targets.vocabulary` in LANGUAGES | `vocabulary`; `describe({ can })` prints it, one generator for all references |
| C8 | question 4 here (PyMOL in the canvas alone) is already answered by CDN-CALL: composed in the call | drop the question; the bare minimal spec gets the error only |
| C9 | the element's answer: a symbol here, "whatever form Gate 1 gives it" there | M2's `element.molstar`; `View.describe()` beside `ready` |
| C10 | structures: labels here, numbers in LANGUAGES, `ref` in CDN-CALL | the text shows all that exist: `#1 1CBS (ref 'mine')`; only `#n` and `ref` address |

## Cut or postpone

- **Cut**: `reference/` in git; `llms.txt` in packages; label paths; five of the draft's examples but one; a second vendor's agent before the first result exists (then do it early, not "once before 6.0":
  it is the only guard against measuring one model's habits).
- **Postpone**: seven of ten pages; WORDS beyond what the logs show; Seq\*'s `describe({ can })` (its state text is wanted by tasks 4 to 6, its commands by none); from the screen to
  code (the draft is right; also drop "start from what you see" until a task asks); the 144 runs of the last gate.
- **Keep first**: ERRORS. It is small, known, and helps with no guide.

## The order that shows soonest whether this works

1. **ERRORS** (the draft's three, the silent MolScript word, the second hidden reason), now, with the layers' mend.
2. **CHOICE** probe: about 60 short runs, no judge, no packages. It tells the author how far "the default thing" is, before anything is built, and what agents write
   first, which CALL-2 waits for.
3. **Six tasks by hand**: 1, 3, 4, 7, 10, 12, two runs each, read by a person, no runner. The causes found decide what the runner must judge.
4. **CALL** and **`describe`** together, on one design of the object and the element.
5. README first screens, FOUND, the map with *Needs*, `molstar-select`.
6. The runner, both arms on the same packages, six tasks × 6. Then pages, one a cause.

## Notes

- `describe`'s 4,000 characters: say what is cut first; failures and warnings never are. It does not wait for a load: its first line says one is running.
- "Removed by `dispose`" needs a test with two apps in one element in turn, and React's double mount.
- "The words may change in a minor release": the page must then say not to match them.
- Not checked: Seq\*'s forty rows from FASTA end to end, video export in Node, the size of PyMOL's reader, that `describe` can count drawn objects cheaply.

## Questions left for the author, after these changes

1. `plugin.describe()` and `element.molstar`, public for all of 6.x? Recommended: yes.
2. The choice probe first, with live search in one half? Recommended: yes.
3. The whole budget (some 300 runs as drafted; about 60 short and 90 long on one model as ruled here), its limit set after step 3? Recommended: yes.
4. A line in 5.x's README, the only page of ours at `latest` today? Recommended: yes, one line naming what Mol\* is for.

**Sources**: code.claude.com/docs/en/headless, code.claude.com/docs/en/skills, agentskills.io/specification, tanstack.com/intent/latest/docs/overview,
nextjs.org/docs/app/guides/ai-agents, vercel.com/blog/agents-md-outperforms-skills-in-our-agent-evals (each read 2026-12-24).
