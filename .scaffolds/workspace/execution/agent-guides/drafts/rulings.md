# Rulings: where the three drafts and their reviews disagree

2026-12-24, by the orchestrator, for the drafts' second version; the author's at Gate 1. A review's finding not named
here is taken as written.

## One surface

1. **The call** is `createView(element, spec)`, in a package of its own, `@molstar/view`. `import … from 'molstar'`
   reaches it. The CDN has two files and **one global, `molstar`**: 5.x's (`Viewer`) and the view's (`createView`), in
   either order.
2. **The first release** is the review's smallest: a structure or several, a sequence, `representations`, `colors` (a
   color, a theme, rows), `labels`, superposition, `focus`, `onClick`, `onError`; `ready`, `update`, `dispose`, `spec`,
   `plugin`, `describe`. `run`, `script`, `language` and `extensions` are the second, in the same 6.0.
3. **One way to ask: `describe()`**, on the plugin, `SeqViewer` and the view, its code fetched when called.
   `describe({ can })` (built) is what there is. `element.molstar` is `{ version, describe, app }`, gone after `dispose`. No
   `whatIsOn`, no `whatThereIs`, no `ask` entry.
4. **A residue**: events, docs and data say MolViewSpec's names. Read as input too: PyMOL's words as an object,
   `{ chain: 'A', resi: 45 }`, by the authors' numbers; the two never mixed in one object.
5. **A structure** is addressed by its scene number (`#1`, never reused while anything is open) or the `ref` a page
   gave. Never by its label.
6. **`language` is one setting**: the language of `run` and of selection text. Another one is named by its prefix
   (`chimerax: /A:45`).
7. **`run(text, { language })` never rejects.** Its result has the output and each issue with its place and what to
   write.
8. **The languages** are inside the plain script and a chunk of the module.
9. **Added words** have one shape, `words: [{ name, about, select | values | value | run }]`, on any composed part;
   their bodies are text first. They reach targets and commands, in every dialect. The IR stays private. Values are kept
   on the model, not in a page-wide table.
10. **Untrusted specs** run under the origin a page names (`origin: 'url'`).

**1 is overruled by the author** (2026-12-24): "it should be composable, like a monad. because everyone wants their
different flavor of 'simple'". The call is redrawn from parts that combine; a person's own "simple" is a function that
returns a part. The one global and the package stay. 2 and the fields it names follow the new shape.

**The console teaches, when asked** (the author, 2026-12-24): the guidance is off by default; one line, once a page,
says how to turn it on. On, it says the right way and what there is. A real failure stays an error in the console, as
today. Designed with the parts.

**Help is for the development phase** (the author, 2026-12-24): the guidance, `describe()` and the long texts are one
module, fetched when asked for; a finished page never does. From npm the same help: skill texts in each package a person
starts from (`molstar`, `@molstar/view`, `struct-plugin`, `struct-viewer`, `seq-viewer`), each about that package. This
widens 13; ASK-TASKS' Decision 4 follows after ERRORS.

## Scope

11. ChimeraX: selections first, then the review's sixteen commands. Not in v5's `Script`, not in MolViewSpec's file
    format.
12. Wrong today, in PyMOL and VMD both, is fixed before anything is added.
13. The guides: three texts (the README's first screen, `molstar-start`, `molstar-select`); each further page answers a
    cause seen in a run. One page a subject; the site's page is the source.
14. The evals: the choice probe, then six tasks by hand, then a runner. Every number is said with what it cannot show.
15. The generated reference is made at `pack`, not kept in git.

## Open, the author's

- `structure('1cbs')` shows the biological assembly (answered 2026-12-24). For the languages' own commands it is still
  open; recommended: the file, as the programs do. Does `open 1cbs` (and `fetch`, `load`) show the file as it is, as
  PyMOL and ChimeraX do, or its biological assembly, as Mol\* does?
- May the plain view have every feature, fetched on first use? It depends on what that adds to the start: measured by
  CDN-CALL first.

## Mol\* is a part of the app around it

The author, 2026-12-24, of the sidebar in the "Your own look" story: it "should also be controllable and it should show
the right context depending on the app", as "a principle for how the guides should feel. basically mol\* should feel as
a natural extension of whatever app embeds it".

- A guide, an example or a demo starts from the app, never from the viewer: its layout, its words, its fonts and colors;
  the picture stands in it.
- What stands beside the picture is about what the app is doing now. No "Load structure" where the page chose the
  structure; no tool the app has no use for.
- The app moves the picture and its panels, and the picture answers the app: a click is the app's event.
- An agent's result is judged by it too: could a visitor tell where the app ends and Mol\* begins? (ASK-TASKS: a line of
  the read by hand.)

## The parts are an extension; specs stand side by side

The author, 2026-12-24: "we should actually expose molviewspec (and potentially) other "Specs" easily", and the parts
"should be its own "subpackage" imo (which the main molstar just "composes")", "another "extension"".

- The parts are a package of their own, made as an extension is; `molstar` composes it. MolViewSpec is as easy to reach.
- This changes what the earlier rulings say of where the parts live. The plain object of a place says `residue`, not
  `resi`.

## Why Mol\*, and not a viewer written in one go

The author, same day: "mol\* encodes a lot of scientific knowledge about structural data". Every front door says it, by
example rather than by claim: bonds and their orders, assemblies, numbering, alternate positions, secondary structure.
And two more reasons of the author's: reproducibility (a view is data: saved, opened again, checked by others), and who
relies on it (RCSB PDB, PDBe and others).

## The public guides do not talk about being found

The author, 2026-12-24: the Storybook's talk "should not give a lesson about mol\* discoverability". What we do so
agents find and choose Mol\*, and how we measure it, stays in the plans and the author's own slides; a guide, an example
or a docs page is about the reader's app.

## The talk goes along with the building

The author, 2026-12-24, at the slide "Where we are": "this presentation should go along with actually building these
things!" Taken as: build what the talk shows, by the designs' recommendations, which stay open to the author's word.

- Order: MVS-PAGE, SPECS, PARTS-1. PROBE informs the parts' names and errors; it no longer decides whether they are
  built.
- Each step of the talk is a step of a real example: its code is the example's own source, its prompt the one that made
  it, its app that example running. A step not built yet says so on the slide.
- What a slide asks for is seen beside it (the author, at the angle that is not drawn): fixed as the parts are built, no
  slide left that only tells.
- The slides are the guide (the author, 2026-12-25: a page beside them "just repeats the slides", "i like that format
  better anyway"): one page under Guides. A slide needs its context: a situation, then something real to see; no remarks
  about how we made it, no "Where we are".
- Outside this repository, paid runs and publishing are still asked for.

## A lesson has sources, and a student's side

The author, 2026-12-24: "we should actually base this on a real text book or an article... and always cite where things
came from", and "a few slides about "student's perspective"": a student asks the agent, it answers with Mol\*.

- Each fact of a lesson, a guide's example or a demo is cited beside it, or measured in a file it names. The teaching
  app too: its text is checked against its papers before a person reads it.
- The first lesson was wrong in one line until its paper was read (the acid "closed in on all sides"): facts come from
  the source, not from memory.
- An app names what is pointed at, and what stands in its text (a row, a button) lights the same thing in the picture:
  `mount` does the first by itself (SPECS), the example shows the second.

## A lesson is one HTML file, and the file goes on

The author, 2026-12-24: the agent produces "an HTML page you host somewhere", then a "student can point the agent to the
very same HTML file and continue asking". Taken as, for the guides, the teaching example and what `mount` needs:

- The page an agent writes for someone is one file: its text, its parts and its sources as written, nothing packed;
  Mol\* from a CDN at an exact version, the structure from its archive. It works from any static host.
- The file is enough for another agent to go on: which structure, what is shown, what is said and from where can be read
  in it, without running it. `describe()` adds what is on the screen now.
- It goes on in a copy; the original is not changed. The page says so itself (the author: "there would actually need to
  be agent guidance in the HTML page itself … so that this doesn't feel like magic"): a short note in the open, for "an
  agent answering questions about this", by the page's owner: the copy, look and measure in the structure, show it in
  the picture, cite, a hint and no answer to the quiz; and a link to Mol\*'s guide at the page's version.
- The note is information, not orders: an agent is right not to obey a page by itself. So it is never hidden, asks only
  for what helps the reader, and the person can point at it. The starting guide has the note as a template, to be
  changed; Mol\* adds none by itself.

## Tested later, from another angle

The author, 2026-12-24: "we are in a design phase now and preparation, and then we will test this "independently" later
from another angle." Taken as:

- This branch designs, builds what the designs settle, and prepares. TASKS and stage 4 are not its gates; no agent runs
  here.
- The later test is not ours to shape: its requests, its proteins and its judge come from outside this work. The tasks
  in [ask-and-tasks.md](ask-and-tasks.md) are an offer to it, not its plan.
- What is built here is sound and well reviewed before the merge (the author, the same day): each lane's code read by a
  fresh reviewer, its fixes proved by a test that was red. The later test finds what guides lack, not our bugs.
- So nothing is tuned to our own tasks, and a page or a slide says "designed" or "built", never "tested with agents".

## Versions: the caller's choice, a mark where parts meet

The author, 2026-12-24, asked whether the parts API should be versioned in code, "or an overkill?", with `@latest` in
mind, "but then again, this is on the "caller"". Taken as (the marks are our recommendation, open to the author's word):

- The functions are not versioned (no `v1.show`, no `/v1` entry). npm's majors do it; a `/v2` entry can be added beside
  today's when needed.
- A part carries a number nobody writes; `mount` refuses one of another major by name. `definePart` sets it too: other
  packages build on it.
- No saved format of the parts: what is saved or sent is MolViewSpec, which has its version.
- A page that loads `@latest` follows every change by its own choice. Ours: every example, guide and error text writes a
  version, never `@latest`, v5 pages 5 and v6 pages 6, and says how to check which applies (`v6/start/installation.md` ›
  Which version to write); the guide module, asked for while building, says so when the module's own address has none,
  with the line to write. Where a CDN redirects, the address is already exact and nothing can be said.
- A name that goes stays for one major, with a message that says what to write: what agents learned from older pages
  goes on working.

## The first publish turns these lines round

The v6 docs say "not on npm yet" since 2026-12-24 (true, looked up): `v6/index.md`, `start/installation.md`,
`start/first-plugin.md`, `viewers/seq.md`, `viewers/struct.md`, `apps/mvs-stories/src/readme.md`. The branch that
publishes takes them out and sets the examples' versions.

## The teaching app waits for the CDN (the author, 2026-12-25)

The lesson as one HTML file, and the app built from prompts alone, move to a later session of their own: without
`molstar` on a CDN they can't be tried as a student or an agent would. The page that goes with the slides is made now,
from what runs in this repository.
