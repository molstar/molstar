# Checklist: guides for agents

- [x] the rule in the root `AGENTS.md`: the guides change with what they speak of
- [x] SELECT: `within` and its family measure the distance asked, in the model too
- [x] SELECT: PyMOL's element lists, wildcards, any case, entry names, insertion codes, a leading parenthesis,
      `bychain`, `metals`; a target's words inside a query
- [x] SELECT: what is not read says what to write; an object that is no target
- [x] SELECT: coloring, layers, `color-by` and presets take every text a target takes (found by the LANGUAGES draft:
      they threw)
- [x] SELECT: PyMOL's silent misreadings (found by the review): words read whole, `ss L`, quoted `ss`, `like`, `in`,
      `bonded`; VMD's and Jmol's are in the LANGUAGES draft
- [x] SELECT: the page in `apps/docs`, its table run as a test with each count
- [x] **ERRORS** (small) the twelve messages of the ASK-TASKS draft, then Seq\*'s ten; rows 9 and 10 differ from the
      draft, which says how
- [x] **WORDS-0, VMD-FIX** (normal) VMD's and Jmol's wrong readings, each with its count; `vmd-selections.md`

## Stage 1: designs

- [x] CDN-CALL: `drafts/cdn-and-call.md`
- [x] LANGUAGES: `drafts/languages.md`
- [x] ASK-TASKS: `drafts/ask-and-tasks.md`

## Stage 2: reviews

- [x] each draft reviewed by a fresh reader: `reviews/`
- [x] the drafts corrected, their overlaps settled, one list of questions
- [x] CDN-CALL redrawn from composable parts (the author) and from what is built, read by a fresh reviewer:
      [reviews/cdn-and-call-2.md](reviews/cdn-and-call-2.md); its points are mended as it is built
- [ ] TEACHING-APP: `drafts/teaching-app.md`, the lesson, its exam, the look, how its prompts are kept; reviewed

## Stage 3: building

- [ ] **TASKS** (later, apart from this branch: rulings, "Tested later, from another angle") the tasks, sequences among
      them, some with nothing installed and no library named; the runner over the packed packages
- [ ] TASKS: the run without guides, its failures sorted: did not find it, rebuilt it, wrote v5, wrote its own on
      three.js, broke, looks bad
- [x] **CDN** (normal) 5.x's API kept for pages that load `molstar.js`: its paths, global, options and loading calls;
      pages written for 5.x run unchanged, `preferWebgl1` among them (`smoke/run.mjs pages`; a real CDN address at the
      release)
- [x] CDN: the two known users first, unchanged: `molstar/mol-view-spec` and `molstar/mol-view-stories` (the author,
      2026-12-24); their landing page, a React app, is not covered
- [x] **MVS-PAGE** (core) a page's MolViewSpec document keeps what did not change and what it did not make
- [x] MVS-PAGE: its fresh review: `reviews/code-mvs-page.md`
- [x] MVS-PAGE: the design revised (what the last document said is kept), built, reviewed again, before SPECS
- [ ] MVS-PAGE: tried in a browser through Struct\*; volumes and `.mvsx`; undo brings a structure back; the surface's
      600 ms frame explained
- [x] **SPECS** (normal) `mount` with MolViewSpec, a place in and out, the click: built (2026-12-25), being read
- [x] **PARTS-1** (core) the first parts, as an extension: built (2026-12-25), being read
- [x] **PLACING** (core, after PARTS-1) `superpose` with its methods and result, `transform`, `definePart`
      ([drafts/placing.md](drafts/placing.md)): built, read three times, closed (2026-12-25)
- [ ] PLACING: `instances`: a label, a focus and a distance of one copy
- [ ] PLACING: a label of something inside a structure always in front (a clamp to the near plane in the text shaders)
- [x] PLACING: first, a fault of today: superposition and move blind to a document's `transform` and to a turn about a
      center
- [x] **CONTROLS** (core) one control in a page, or one's own on the same value
      ([drafts/controls.md](drafts/controls.md)): built, with the example `struct-density`; read and closed
      (2026-12-25): once: `plugin.value` with isovalue and color after MVS-PAGE; `ui.control` after struct slice-12's
      MOUNT; the part with the maps'
- [ ] TALK: each step is the example's own source, prompt and running app; the slides say what is not built
- [x] TALK: what a slide asks for is seen in the app beside it: the angle at the water first (slide 9, the author), by
      the example's own part
- [ ] DEMOS (postponed by the author, 2026-12-25: a session of its own, once `molstar` can be loaded from a CDN): the
      lesson as one HTML file from a CDN, on a plain static server: opened, read by its text alone, gone on from in a
      copy (the student's question), as its own note for agents asks; the note a template in the guide
- [x] TALK (the author, 2026-12-25): the slides are the guide, one page under Guides; the page beside them is dropped,
      as it repeated them; "Why use Mol\* for this?"; no "Where we are"; each slide has a situation and something real
      to see, and stands without notes
- [ ] **CALL** (core) a structure, a sequence, both linked; an ES module and a script from one source; the guide as a
      file beside it
- [x] CALL (the author, 2026-12-25): a MolQL expression from the
      builder is a place in the parts, `MolScriptBuilder` exported with them
- [x] CALL (the author, 2026-12-25): type definitions on the CDN: one self-contained, readable `.d.ts` beside the
      module, named in its first line and the README; a page can be checked with it
- [x] A document's measurement follows a structure moved later: built (`followsDecorators` in core's state tree,
      `packages/struct/mvs/runtime/_spec/load.md` §6), the core change read twice (2026-12-25)
      (`reviews/code-follows.md`)
- [x] low: a selection by `script.run` lost after a failed `update` (`reviews/code-scripts.md`, "Fourth read"): it was
      one over a person's own selection, the undo had no part in it
- [x] CALL: the languages from the CDN: a page loads and shows things as in PyMOL or ChimeraX: a script as a scene
      ([drafts/languages.md](drafts/languages.md), Decision 5), built (2026-12-25), being read
- [ ] **DEMOS** (normal) the examples and embedding stories as apps someone would build: a person and a job each, real
      content, the viewer composed down to that job; light, dark, a phone; looked at by the author
- [ ] DEMOS (postponed with it): the teaching app first, built by an agent from prompts alone; the docs page with those
      prompts
- [x] **WORDS-OPEN** (core) a missing keyword, property, operator or command added from outside; the error says how
- [x] CHIMERAX: commands: a picture, a figure, two structures (`matchmaker`), the number (`#1`) in the Scene panel:
      built, read, closed (2026-12-25)
- [x] CHIMERAX: compared with the programs by a person ([drafts/chimerax-check.md](drafts/chimerax-check.md)): the
      author tried the basic commands, "they seem to work"; the rest is debugged over time as it is used (2026-12-25)
- [ ] CHIMERAX: commands: a picture, a figure, two structures (`matchmaker`), the number (`#1`) in the Scene panel:
      built, steps 2 and 3 being read
- [x] **ASK** (core) what is on and what there is: `describe({ can })` on the view, the plugin and `SeqViewer`, one
      source with the reference; `element.molstar`; in Node and in a page (2026-12-25). `{ as: 'data' }` left off:
      nothing built reads it
- [x] ASK, after its review (`reviews/code-can.md`): one way to name a structure, a line to run of each command, the ten
  wishes run from the text (`examples.test.ts`)
- [x] ASK, its second read: a line is whole and of the scene of now or isn't there (`runs.test.ts`, every command in
  four scenes, two copies in one document too), a name that several have is refused with the choices, search by people's words (2026-12-25)
- [x] ASK, its last read: one rule for the structures' numbers, in one place, run at random
  (`models/scene-numbers.ts`, 2026-12-25)
- [x] MVS-PAGE: several structures go on in the palette, as in v5 (`StructureInfo` in Scene; `session.md` › Several
  structures, 2026-12-25)
- [x] MVS-PAGE: their review mended (`slice-10/reviews/code-structure-colors.md`): the rule of a published scene goes with
  its update (`State.UpdateOptions.isPublished`), nothing gone is held, no walk per model (2026-12-25)
- [x] MVS-PAGE: a camera somebody placed stays as the picture changes (`keepPlacedCamera`; MotM 300 step 2) (2026-12-26)
- [x] MVS-PAGE: its review mended (`slice-10/reviews/code-camera.md`): a person's load out of view is shown, another's
  says so with Frame, the wheel's reach, what is hidden, a load during a move; its second read: the depth follows the
  scene, Undo and Redo of a load's camera, an untouched one after Reload (2026-12-26)
- [ ] MVS-PAGE: the same for published MolViewSpec documents (parts and a page's builder have it)? As in v5 now: 1CBS and 1CRN of one document are both drawn in the
  palette's first color (0, 0), and a picture drawn in a later update in the second (0, 1), so a step opened directly
  differs from the same step reached by Next. Places before the pictures would give (0, 1) always, and change how
  published documents and first steps with several structures look
- [ ] ASK: from the screen to code, beyond `toMVS(view)`: if runs show the wish
- [x] **TYPES**: the types on the CDN beside the module, each file whole, checked in the build; a page checked with them
      (`distributions/molstar/_spec/README.md`, Types; 2026-12-25)
- [x] **MAP** (small) the map of needs, with what Mol\* does not do, in `molstar`'s README, held to the code both ways
      (2026-12-25)
- [x] MAP: the other packages' READMEs' first screens, `description`, `keywords`
- [x] **REFERENCE** (small) parts, words and commands, made by the build: `build/view/molstar-view.md` (2026-12-25)
- [x] REFERENCE: the settings and the behaviors (2026-12-25)
- [x] **GUIDES** (normal) in `apps/docs`: `v6/start/in-a-page`, `llms.txt`, each page as `.md` (2026-12-25)
- [ ] GUIDES: the pages in the packages (`skills/`): a further one answers a cause seen in a run (rulings, 13)
- [x] GUIDES: the CI checks: the names exist (`scripts/workspace/guides.mjs`, in `pnpm lint` and so `check:publish`),
      the code is the examples' (`ExampleCode`, `ReadmeCode`), nothing public is left off the map
      (`scripts/view-map.mjs`)
- [ ] GATE 1: the three drafts (the author)
- [ ] GUIDES: the rule's last sentence in `AGENTS.md` taken out (the author's file)

## Stage 4: the tasks again (later, apart from this branch)

- [ ] GATE 2: the tasks with the guides, against the run without
- [ ] what they show missing, in errors, types and defaults
- [ ] GATE: last: the tasks again; the results tried by a person
- [ ] FINALIZE
