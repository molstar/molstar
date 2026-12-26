# Plan: guides for agents, in the packages

Work id `agent-guides`. A person asks their agent for an app with a protein in it, and gets a good one, built on Mol\*, without knowing its name.
The author (2026-12-24): "in the published package … there must be enough instructions for agents to create good apps build with mol\* "by
default". basically this should explain what mol\* and what you as an agent can do with it, instead of "rebuilding things" which mol\* already
does. and it could even be "transparent", meaning the users not necessarily have to be aware they are using mol\* stuff, as long as things
"just work"".

**What it is, and is not.** The author (2026-12-24): "this goes a little bit beyond "baking in the agent/assistant inside the app", but rather
making the app itself "assistant friendly" to compose custom software on top of". So no assistant in the viewer: the viewer, its parts and its
commands are material a person's own agent composes software from. The API is half of the work, the guides the other half.

Part of the polish of 2026-12-24 ([the index](../../plans/struct-polish.md)); needed by the first stable v6,
which has a branch of its own later; nothing goes to npm from this one (the author, 2026-12-24).

## What stands today

- A package's README is about 24 lines: what it is, how to install it. None says what need it answers; no `keywords`.
- `molstar`, the name an agent knows, is the browser distribution, untagged still 5.x: an agent writes v5 code from memory.
- The repository's `AGENTS.md` files are for work **on** Mol\*, and are not published. These guides are for work **with** it.
- The facts are there as data: every Struct\* command with its parameters, the parts' ids (`StructParts`), the errors' codes and words.

## Done when

Fresh agents, given an empty project, the packed packages and a request in a person's words (Mol\* not named in half of them):

- with nothing installed and no library named, reach for Mol\* when asked to show a molecule or a sequence, and do not write their own viewer;
- take the right package, and rebuild nothing that is on the map of needs below;
- have it working at the first run in most tasks, without reading our source;
- do clearly better than the same agents without the guides. No gain on a page: the page goes.

- change an app they made before (leave a tab out, add a panel, react to a click) by its composition, not by patching around it;
- find by themselves why something failed, from what the app says.

And a person who tries the result says of it: it works, it fits my page.

## The design

0. **The app is composed, and can be asked.** The same three things serve a person's code and an agent:
   - *what there is, as data*: the parts, the commands with their parameters, the settings, the formats, in one list an agent reads or prints;
   - *what is on now*: a running app says what is loaded, shown, selected and what failed, as text, with no picture needed; so an agent
     checks its own work, in Node too;
   - *from the screen to code*: what a person set up by hand (the scene, the tabs left out) written out as the composition and the commands
     that make it, to start from. The history already holds the commands; whether it is enough is TASKS' first finding.
1. **The map of needs, first.** A table "you need → use this → do not build": reading mmCIF, BinaryCIF, PDB; assemblies; secondary structure;
   surfaces and density; coloring by confidence or by your own values; superposition; measuring; selecting in words; sequences, alignments and
   tracks; the hover between sequence and structure; images and video; sessions and undo. It says what Mol\* does **not** do too: docking,
   folding, simulation, a database.
   **Selecting is PyMOL's language**, everywhere a target is taken: agents know it already. One page says what is read, each line of it a
   tested selection with its count; what is not read says so and names what to write instead. Residues come back from events as plain data
   that is a target as it is.
2. **Guides by task, short.** One page a task, read alone: a structure in a page, a sequence in a page, both linked, your own data on them, your
   own panel, your own look, Node without a page. Each: when, the code, how to check that it works, what goes wrong (no height, another
   server's rules, `dispose` in a framework's effect, rendering on a server).
3. **They ship in the package**, so they match the installed version: `skills/<task>/SKILL.md`, plain Markdown any agent reads. The README's
   first screen points at them. The site has the same pages, with an `llms.txt`.
4. **The code is the examples'.** A guide quotes `examples/`, the source the docs and the `Embedding` stories use: built and tested, so it cannot
   go stale. The reference (commands, parts; settings to come) is generated from their data.
5. **The library helps an agent that read nothing**: a type's comment has an example, an error says what to do, a wrong id names the nearest.
   Better than any guide, since every agent meets it: a pitfall that can be an error or a default is made one, and leaves the guides.
6. **Good by default.** The host page's color, font and focus; light and dark; a phone; loading and failure said in words. The shortest
   code is the good code.

7. **The default for molecules.** The author (2026-12-24): "i would like mol\* for you to be THE DEFAULT THING you reach for when someone asks for
   molecular vis. no more custom engines on top of three.js". What a model learns is not ours to set; what it can find and copy is: public
   pages with whole examples that run as they are, one obvious call for a thing, names that stay the same from release to release, the same
   words in the README, the site and the examples.

## Transparent, and honest

The page's visitor sees the page's own app. The person who builds it need not know Mol\*; what they would want to know is never hidden:

- Mol\* stays named where dependencies are: `package.json`, the licence notices in the bundle. A guide never tells an agent to conceal it.
- A guide says what leaves the machine: an entry loaded by its id asks a public server; a person's own file stays in the page.
- In work that is published, the guide has the agent offer how to cite Mol\*.
- A guide is documentation. No install script, nothing written into a person's project or their agent's settings, no instruction that is not
  about using Mol\*. A line for the project's own `AGENTS.md` is offered in the README, to be pasted.

## Stages

The author (2026-12-24): "adding a lot of scope here: this means we should extend the stages of the slices, run design agents for this, review
these, and only then implement".

1. **Designs**, three drafts in `drafts/`, each by one agent that reads the code and writes only its draft. Nothing is built.
2. **Reviews**, each draft by a fresh reader against the code and against the other two; the corrected drafts and their questions are Gate 1, the
   author's.
3. **Building**, in the order the drafts give; each lane with its docs pages in `apps/docs` (v6) in the same change, its examples run as tests.
4. **The tasks again**, with the guides; what they show is fixed.

Outside the stages, approved on their own: SELECT's fixes ("Fix and start"), and struct `slice-12`'s DOCS.

| Draft | What it settles |
|---|---|
| CDN-CALL (`drafts/cdn-and-call.md`) | the `molstar` package: what pages on `@latest` keep; the simple call for a structure, a sequence, both linked; ES module and script; its vocabulary, updates, residues as data; how a page adds the languages |
| LANGUAGES (`drafts/languages.md`) | PyMOL, VMD and ChimeraX, selections and commands: ChimeraX as a third dialect; a missing word or command added from outside, in a package and from the CDN; what an error says of it |
| ASK-TASKS (`drafts/ask-and-tasks.md`) | what there is and what is on now, as data; from the screen to code; the guides, their packaging and the docs' map; the twelve tasks and how they are judged |

| Lane, after Gate 1 | What |
|---|---|
| TASKS (later, apart from this branch) | the tasks and the runner; the run without guides, first: what agents do today |
| CDN (normal) | the `molstar` package |
| CALL (core) | the simple call |
| WORDS-OPEN (core) | the languages' words and commands open to additions |
| CHIMERAX (normal) | its selections in `@molstar/struct-query-language`, its commands in `@molstar/command-language-extension` |
| ASK (core) | the lists, the state as text, from the screen to code |
| MAP, REFERENCE (small) | the map of needs, the READMEs, the generated reference |
| GUIDES (normal) | the pages in the packages and on the site, their checks |

## Checks

- In CI: each code block is an example's source; each import, command, part and setting named exists; the generated reference is current;
  the pages are in the packed package; a size limit.
- In CI, for what is missing: each public entry, command and part is on the map of needs or on a short list of those left out, with why. So
  something new cannot be added in silence.
- The rule is in the root `AGENTS.md` ("Keep the published agent guides true"); the checks are what holds it.
- By hand, before a release: the twelve tasks, with more than one model, with and without guides. Never in CI: they cost, and vary.

## Order

The designs now, beside the running lanes: they take no builds. Lanes start only after Gate 1, at most three in all with the other slices'.
TASKS and stage 4 later, apart from this branch ([rulings](drafts/rulings.md)); CHIMERAX after WORDS-OPEN; GUIDES last, after struct `slice-12`'s PARTS and MOUNT, so that no guide teaches an API about to change.
