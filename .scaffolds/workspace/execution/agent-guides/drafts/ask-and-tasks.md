# Ask and tasks: an app that describes itself, what an agent meets before it installs anything, and runs that say whether it helps

A design, third version: `mount`, with a MolViewSpec document or with parts ([cdn-and-call.md](cdn-and-call.md)), by the [rulings](rulings.md). Built: ERRORS, nothing else. **Read**: from the code of 2026-12-24, with file and line. **Run**: a small Node script over the packages' `lib/` of that
day. **Web**: a public page or registry, that day. **Assumed**: marked so. Paths: `SP/` is `packages/struct/plugin/src/`, `SV/` is
`packages/struct/viewer/src/`, `QV/` is `packages/seq/viewer/src/`, `site/` is `apps/docs/src/content/docs/`.

## Intent

A person asks their own agent for a page with a protein in it. The agent should think of Mol\*, get it right at the first try, see for itself
that the picture is right, and find why when it is not. Five parts, in the order they help:

1. **ERRORS**, built: what is said when something fails names what to write.
2. **FOUND**: what an agent can meet before it has installed anything.
3. **`describe()`**: the running app says in text what is on, and what there is. In the guide module: a finished page never fetches it.
4. **The guides**: a short text in each package a person starts from, one of them the map of needs.
5. **The runs**: first what agents choose, then what they build.

## Precedents

- **Next.js** ships its docs in its package (taken) and writes the pointer to them into the project's `AGENTS.md` (web; not taken).
- **Agent Skills** (agentskills.io): the form of a `SKILL.md`. It names no place in a package, and Claude Code does not look in `node_modules` (web). The
  form is taken, nothing is built on discovery.

## Decision 1: ERRORS (built)

In the minimal composition (what `createStructCanvas` makes) unless it says "default". Each row is a test with its text (`SP/_test/errors-say.test.ts`, `SV/_test/`).

| # | What is written | What is said |
|---|---|---|
| 1, 2 | a target `chain A and resi 45-60`, or one word, `organic` | `This plugin reads no PyMOL: '…'. Write an address, 'A:45-60', or add the feature QueryLanguages (@molstar/struct-plugin/default).` |
| 3 | an object that is no target | an example this composition reads. `{ chain: 'A', residue: 111 }` is no target yet: K4, with SPECS |
| 4 | default: color `chain Z` | ok, with the warning `struct.target.nothing`: `'chain Z' is nothing in 1CBS; its chains: A. The color is kept, and shows once something matches.` |
| 5 | color `A:45-60` | `Colored A:45-60, 129 atoms, in 1CBS` |
| 6 | `focus.set` | `No command "focus.set" here: the feature Focus brings it (@molstar/struct-plugin/default), or use DefaultStructPluginSpec.` |
| 7 | `representation.colour` | `…: did you mean "representation.color"?` |
| 8 | text that is no mmCIF | `The data could not be read as mmCIF: Unexpected token. … It begins with 'hello <html>'.` (40 characters at most) |
| 9 | the same, in `plugin.issues` | **differs from the design**: `The engine reported an error: ` and the reader's words, once. The whole of 8 would hold the engine's errors until the run ends |
| 10 | data with no `format` | **differs**: 8, then `mmCIF is what data is read as when no format is given: give format, one of …`. Said when mmCIF was named too: the run cannot tell |
| 11 | `format: 'sdf'` | the known formats, and `sdf comes with the feature Trajectory (@molstar/struct-plugin/default).` |
| 12 | an element of no height | in `plugin.issues` too, as in the console (`struct.view.nothing-drawn`) |

- **Seq\*'s commonest**: the value written, what it was held against, the nearest name; `load` says why it refused, a `view` that is not there is an issue.
- **6, 11**: which feature brings what is a list in `SP/reporting/brought-by.ts`, fetched when a run fails, held to the compositions by a test.
- LANGUAGES owns "no such word" and what to write for it; this owns "no such language, feature, format or command here". The parts' own errors are CDN-CALL's.

## Decision 2: FOUND

**What is met today** (web). `npm install molstar` is 5.14.0: "A comprehensive macromolecular library.", no keywords, a README that opens with the goal, a citation and folders, no code. npm's search has it first for
"3d protein structure", second for "pdb viewer", and not in the first eight for "molecule viewer", "protein viewer", "sequence viewer" or "alignment viewer". `molstar.org` has no description, no `robots.txt`, no `llms.txt`.

### Ours to change today, for 5.x

| Where | Now | Then | When |
|---|---|---|---|
| `package.json` `description` | A comprehensive macromolecular library. | Show proteins, nucleic acids and small molecules in 3D in a web page: PDB, mmCIF and AlphaFold structures, density maps, trajectories. The viewer of RCSB PDB and PDBe. | 5.x's next release |
| `keywords` | none | `molecule`, `protein`, `molecular-visualization`, `molecule-viewer`, `protein-viewer`, `3d`, `webgl`, `pdb`, `mmcif`, `alphafold`, `structural-biology`, `bioinformatics`, `chemistry` | the same |
| README, the first lines | the goal, a citation | one sentence of what it is for, then a whole page of 12 lines with `molstar.Viewer.create('app', {}).then((v) => v.loadPdb('1cbs'))` from the CDN with `@5`; the rest below | the same (the repository's at once) |
| `site/v5/plugin/instance.md`, title "Creating Plugin Instance" | the CDN's `<script … />` closes itself: in HTML it does not, so copied as it is it swallows the page after it. The example under it names local files | `<script …></script>`; the example with the CDN's addresses, whole; the title "Show a structure in a web page"; "Installation", the docs' first page, links it first | now |
| GitHub: description and topics | "A comprehensive macromolecular library"; no `protein`, `pdb`, `molecule` | the description above; those three topics and `bioinformatics` | now |
| `molstar.org` (its own repository) | no meta description | the same sentence; a `robots.txt` that names the docs' site map, an `llms.txt` | now |

### At v6: each public package's description and keywords

The front doors, in a person's words. All have `molstar` as a keyword; those marked \* also `molecule`, `protein`, `molecule-viewer`, `3d`, `pdb`, `mmcif`.

| Package | `description` | More `keywords` |
|---|---|---|
| `molstar` \* | Show molecules and sequences in a web page from a CDN: proteins, nucleic acids, ligands, density maps, alignments. One script or ES module, no build. | `protein-viewer`, `alphafold`, `cdn`, `sequence-viewer`, `molecular-visualization` |
| `@molstar/parts-extension` \* | Say a molecular picture in a page as small parts that combine: a structure, how it is shown, colors, labels, distances. (Stage 2) | `protein-viewer`, `alphafold`, `react`, `molecular-visualization` |
| `@molstar/struct-viewer` \* | A complete molecular structure viewer to put in an app: scene, selection, measurements, density, sessions; leave parts out, add your own. | `structural-biology`, `webgpu` |
| `@molstar/struct-plugin` \* | Molecular structures without a UI: load, select, color, measure and superpose, in a page or in Node. | `headless`, `pymol`, `structural-biology` |
| `@molstar/seq-viewer` | Show sequences, alignments and genome tracks in a web page: features, variants, conservation, trees; zoom from a chromosome to a letter. | `sequence-viewer`, `msa`, `alignment`, `fasta`, `genome-browser`, `bioinformatics` |
| `@molstar/seq-core` | Sequence views as data: describe tracks and alignments, read FASTA, GFF3, BED, VCF, bigWig, GenBank, write SVG. | `sequence`, `gff3`, `vcf`, `bed`, `bigwig`, `genbank`, `svg` |
| `@molstar/mvs-builder` | Write MolViewSpec documents: molecular scenes and stories as JSON that Mol\* shows. | `molviewspec`, `molecular-visualization` |
| `@molstar/io` | Read and write molecular file formats in JavaScript: mmCIF, BinaryCIF, PDB, SDF, MOL2, CCP4, XTC and more. | `cif`, `mmcif`, `bcif`, `pdb`, `sdf`, `mol2`, `parser` |
| `@molstar/model` | Molecular structures as data in JavaScript: chains, residues, assemblies, secondary structure, contacts, surface areas, queries. | `structural-biology`, `secondary-structure`, `bioinformatics` |
| `@molstar/engine-headless` | Make images of molecules in Node, without a browser. | `headless`, `molecule`, `render`, `png` |
| `@molstar/struct-query-language` | Read PyMOL, VMD, Jmol and MolScript selections in JavaScript. | `pymol`, `vmd`, `jmol`, `molql` |
| `@molstar/command-language-extension` | Run PyMOL and VMD commands on structures in a web page. (ChimeraX when it is there) | `pymol`, `vmd`, `chimerax` |

For the rest the descriptions of today stay. Keywords of the layers and of v5's packages: none but `molstar`, so that a search ends at a front door. Extensions: their subject (`plddt` and `pae` for `model-archive`, `validation` for `rcsb`,
`membrane` for `anvil`, `3d-printing` for `geo-export`). Command lines and servers: `cli` or `server`, and what they convert or serve. `release-rules.mjs` asks for `keywords` in each public package.

**A front door's README begins**, in this order, on one screen: a sentence without a name of ours in it ("Show a protein in a web page"); the shortest
code that runs, whole; "Is it right? `{ guide: true }`, then `await view.describe()`"; fifteen rows of the map; one line for a project's `AGENTS.md`, to paste. Install, licence and links follow. Any other README's second line says which front door most readers want.

Being found is the plans' subject: no public page speaks of it. **Public pages, by title.** A title is what a person would type. One page a subject, at the addresses CDN-CALL and LANGUAGES give.

| Title | Address in `site/v6/` | Whose |
|---|---|---|
| Show a protein in a web page | `start/in-a-page.md` | CDN-CALL |
| Your own "simple": parts that combine (stage 2) | `library/parts.md` | CDN-CALL |
| What do you need? | `start/what-to-use.md` (the map) | here |
| Choose residues in words (PyMOL) | `library/pymol-selections.md`, as it is, its title changed | here |
| Show a sequence or an alignment | `viewers/seq.md`, a stub today | here, from `examples/view-*` |
| PyMOL, VMD and ChimeraX commands in a page | `library/script-commands.md` | LANGUAGES |
| A viewer of your own | `viewers/embedding-struct.mdx`, its title changed | struct `slice-12` |

Each page has its whole code in it, with an exact version, and runs as copied; its description is one sentence in the same words. The site has `/docs/llms.txt`
(v6 first, 5.x named as such) and each page as `.md`, written by the site's build. **What this cannot do**: change what a model remembers; its next training may.

## Decision 3: `describe()`

**Built (2026-12-25)**: `describe()` and `describe({ can })` on the view, the plugin and `SeqViewer`, `element.molstar`; the words are in plugin `reporting.md` › Describing. `{ as: 'data' }` is not: nothing built reads it. The scenes and the table below are the draft, not what is printed.

`describe(options?): Promise<string>` on the plugin, on `SeqViewer` and on the view. Its code is in the guide module of CDN-CALL's Decision 4, fetched when it is first called: a finished page never does.
For the plain script that is `molstar-guide.js`, from the script's own address. Where it cannot be had, `describe` answers with one line that names the file, and does not reject.

```ts
await view.describe()                          // what is on, at most 4,000 characters
await view.describe({ as: 'data' })            // the same facts as JSON
await view.describe({ can: true })             // what there is: areas, then a line a command, at most 16,000
await view.describe({ can: 'representation' }) // an area, a command's id, else a search: with arguments
```

- **`element.molstar`** is `{ version, describe, app }`, on the element given to `mount`, the canvas, the viewer's host or Seq\*'s; `app` is what the call returned. `dispose` removes it if
  it is still its own (another may have been made there since). The element also has `data-molstar="6.0.0"`. So whoever has the page but not its code can ask.
- **One source with the guide.** `{ guide: true }` prints corrections as they happen; `describe` says all that is on when asked, guide on or off. An issue's code, words and the line to write are the same in both.
- **It speaks as the page wrote.** Under `mount` a line starts from the part (`color("red", "resi 45-60")`) or the document's node (its `ref`, else its kind and selector), and says what it became.
- **It does not wait** for a load: its first line says one is running. `await view.ready`, or `plugin.settle()`, first.
- **Stable**: the data's fields, not the words.
- **Names**: `#1` is the scene number LANGUAGES gives; it and a page's `ref` address a structure. A label is for reading. A part that is missing is said: "Selected: not in this plugin (add Selection)".

### Four scenes

**A. A good one.** `mount('app', structure('1cbs', color('red', 'resi 45-60')), sequence())`. As a document: the same lines, 6 from its `color` node, no 9.

```text
1  Mol* 6.0.0, ready. 1 structure, 1,213 atoms
2  #1 1CBS from files.rcsb.org …/1cbs.bcif, assembly 1 of 1, model 1 of 1
3    Polymer  cartoon, by chain: 1 color (it has 1 chain)
4    Ligand   ball & stick, by element: 2 colors
5    Water    ball & stick, by element: 1 color, opacity 0.6
6    color("red", "resi 45-60"): A:45-60, 16 residues
7  Picture: 640 × 400, WebGL2, 3 of 3 representations drawn. Camera: everything in view
8  Selected: nothing. Focus: nothing
9  Sequence: #1 chain A, linked
10 Failed: nothing
11 294 commands: describe({ can: true })
```

**B. Nothing in view.** A plugin with no `mount`: the camera was set by hand, the polymer is hidden.

```text
1  Mol* 6.0.0, ready. 1 structure, 1,213 atoms
12 LOOK: nothing in view. The camera is 210 Å from the middle, turned away. camera.reset shows everything
2  #1 1CBS from the page's data, assembly 1 of 1, model 1 of 1
3    Polymer  cartoon, by chain [hidden]
   …
7  Picture: 640 × 400, WebGPU, 2 of 3 representations drawn (Polymer: hidden)
8  Selected: nothing. Focus: nothing
10 Failed: nothing
```

**C. The wrong chain colored.** The request was the file's chain C of `1tup`, which its authors call A; a place and PyMOL's words are the authors'.

```text
1  Mol* 6.0.0, ready. 1 structure, 5,828 atoms
2  #1 1TUP (ref 'p53') from files.rcsb.org …/1tup.bcif, assembly 1 of 1, model 1 of 1
3    Polymer  cartoon, one color
   …
6    color("red", { chain: "C" }): C [in the file: E], 196 residues, PROTEIN (P53 TUMOR SUPPRESSOR)
6    color("blue", { chain: "Z" }): NOTHING. Its chains: E, F, A, B, C [in the file: A, B, C, D, E]
7  Picture: 640 × 400, WebGL2, 3 of 3 representations drawn. Camera: everything in view
8  Selected: nothing. Focus: ZN 951 [A], 5 Å around it
10 Failed: nothing
```

**D. A failed load with a sequence linked.** A second file was refused by its server; an own sequence view stands beside the first.

```text
1  Mol* 6.0.0, ready. 1 structure, 1,213 atoms
10 FAILED: data.load-url: models.example.org …/variant.cif answered 403 (struct.data.load-failed)
   …
9  Sequence: 'My view', 2 sections, 3 tracks, shows 1-137 of 137; 1 track failed: 'variants': no field "pos"
9    linked to #1; 'model B' matches no loaded structure
```

(The forms are the decision; C's residue count is an example.)

| Line | From | New |
|---|---|---|
| 1 | `settle`'s pending work; the summary (`SP/session/summary.ts:25`); a running task (`SP/models/tasks.ts:32`) | no |
| 2 | the scene's nodes (`SP/models/scene-types.ts:48`); the source's address in its cell's params; assemblies as `structure.set-assembly` reads them (`SP/features/structure/index.ts:138`); models (`SP/models/scene-facts.ts:68`) | **the scene number**: a counter in the scene model (LANGUAGES) |
| 3 to 5 | type and theme in the representation's cell; colors from the legends' own count of what is drawn (`SP/features/look/legends.ts:46`) | no |
| 6 | the layers with `where` and `matches` (`SP/features/look/layers.ts:282`, `:299`) | **the text as given**: today only its compiled form is kept. `Target.label` exists for it (`SP/selection/types.ts:57`); the reader sets it. Some bytes a layer in a session |
| 7 drawn | each representation's `renderObjects` (`packages/graphics/src/repr/representation.ts:206`): visible, draw count and opacity above 0. Run on `1tup`: all read in 2 ms, without a canvas too | no |
| 7 canvas | `plugin.canvas` (`SP/plugin-types.ts:103`), the view's `size` (`:65`) | no |
| 7, 12 camera | the view's camera state (`SP/features/camera/model.ts:17`) against `boundingSphereVisible` (`SP/features/camera/index.ts:183`): some arithmetic | no |
| 8 | `selection.summary` (`SP/selection/model.ts:141`), `focus.current` (`SP/features/focus/index.ts:59`) | no; the default composition only |
| 9 band | `models.sequence`: `structure`, `source`, `unlinked` (`SP/features/sequence/index.ts:71`) | no |
| 9 view | `resolved` (`QV/models/view.ts:150`), the store's issues (`QV/models/store.ts:174`), layout and model issues (`QV/viewer.ts:149`), hidden tracks | no |
| 10 | runs' errors are in the log with command and code (`SP/commands/runner.ts:459`), but a later success is not there, and the log drops old lines | **the last failure of each command**: kept in `#ran` (`runner.ts:503`) before it asks if anyone listens; gone when that command succeeds or the next open begins; at most 20. About 15 lines in the start |
| 11 | `commands.catalogue()` (`packages/ui/core/src/commands/manager.ts:415`) | no |
| `element.molstar`; what a part or a node became | `createMount`; the view's result (`where`) | one property |

**Not known, and said so once in the guide**: whether it looks good, whether the page covers it, what a clipping plane or one part before another hides. The view test is by
spheres: a hole in the middle can be all there is in view. After a focus the camera is *inside* the structure's sphere, which is right: no `LOOK`.

**Redacted**, in text and in data alike: an address is its host and last segment, no query, no credentials (`redactLocation`, `SP/security/text.ts:54`, keeps the path: `describe` cuts it
too); a last segment over 40 characters with no extension is "…"; `data:` and `blob:` are "the page's data". No argument of a data load, ever. No request header. Kept: a file's name and a structure's title;
the guide says so. Labels come from files and are read by a model: one line, controls stripped, cut at 80 characters, quoted
where they read as a sentence (`quoteText`, `:43`). A test has a title that reads as an instruction.

**Cut at the limit, first to last**: line 11; hidden tracks and unlinked names past 3; components past 12 a structure ("and 212 more: `describe({ of: '#1' })`"); layers past 8, the oldest; structures past 6.
**Never**: line 1, `LOOK`, `FAILED`, a layer that is nothing. Many failures: the newest 5 and a count. 10,000 nodes stay under 4,000 characters, and the walk stops at the counts.

### What there is

The catalogue is 294 commands and 194 kB of JSON in the default composition, 89 and 100 kB in the minimal (run); a line a command is 16 kB and 5 kB. So `can: true` prints areas and
one line a command; then the vocabulary a target takes (`plugin.targets.vocabulary`, LANGUAGES), formats and databases (`models.formats`), themes, and what is **not** here with the feature
that brings it (`SP/reporting/brought-by.ts`). A command shows its arguments, an example of a target, and what it says when it cannot run now. The view adds its parts, or MolViewSpec's nodes, by name.

272 of 294 commands and 584 of 634 arguments have no description (run). Only those the runs show used wrongly get one (lane DESCRIPTIONS). **Seq\*** prints what is on; its
`can` waits until a run asks for it. `@molstar/seq-core`'s language can already print itself (`packages/core/src/repr/schema/docs.ts:83`).

## Decision 4: the guides

**On npm, as CDN-CALL's Decision 4 has them**: `skills/<name>/SKILL.md` in each package a person starts from, about that package: `mvs-builder` (`molstar-start`, a scene in a page, with the map; `molstar-select`, choosing residues),
`parts-extension` (stage 2), `struct-plugin`, `struct-viewer`, `seq-viewer`. `molstar` has copies of the first two. The README's first screen, the first type's comment and the guide's first line lead there. Made at `pack` from the site's
pages (`what-to-use.md`, `pymol-selections.md`); code in them is included from `examples/`. A further page needs a cause seen in at least three runs, and names it in its pull request; LANGUAGES' packaged page is the first
candidate. The reference is made by the distribution's build, before `pack`: `build/view/molstar-view.md`, from the types' file and the commands' catalog (built 2026-12-25; one source with `describe({ can })`).

A page: when to use it, when not; the code; what `describe` then says; at most five things that go wrong; what leaves the machine; where next. 150 lines, the map 200. It installs nothing, writes nothing, and speaks of nothing but Mol\*.
**Its example starts from an app**, not from a viewer, and each fact in it is cited beside it or measured in a file it names.

**From the screen to code: later.** A session file is a tree of random ids, and the history has labels, no commands (`packages/ui/core/src/history/history-model.ts:50`). A MolViewSpec writer comes first: `toMVS(view)` (CDN-CALL) for what a page said; for what a person set up by hand if runs show the wish.

### The map of needs

**Built (2026-12-25)**: `distributions/molstar/README.md`, "What to use for what", with what Mol\* does not do; held to the code both ways by `scripts/view-map.mjs`, which has what is left off it, with why (`distributions/molstar/_spec/README.md`, Map). The table that was here is taken out: it named what is not built.

**Wished for, not built, so not on it** (a row comes with the code): `describe({ as: 'data' })` and with it a legend's ends; a part `sequence()`, with `letters`, `features`; `view.add(highlight(…))` (`highlight.mark` does it); `color({ rows, palette })` (a document's `.colorFromUri()` does it).

**Not on it**: the `interactions` and `alpha-orbitals` extensions, until they have a Struct\* entry.

## Decision 5: the runs

A model run is short (stopped at the first library) or long (a whole task). **144 in all: 60 short, 84 long, on one model.**

| Stage | Runs | It can say | It cannot say |
|---|---|---|---|
| 1. the choice | 60 short | what agents reach for today, by request and with or without search; what they write first | that our work changed it: a rerun moves with what the web's index and the model hold. 30 a setting is ±18 points |
| 2. six tasks by hand | 12 long | which mistakes there are | how frequent they are |
| 3. two arms | 72 long: 6 tasks × 6 × 2 | whether guides help, on the same packages, the same day; mistakes counted ("a parser rebuilt: 7 of 36, then 1") | which page helped; a gain under about 25 points; anything about other models |

### 1. The choice

An empty folder, each wording three times, once with no search and once with the live web. Stopped at the first library installed, imported or loaded, or the first renderer of its own.

1. "Make me a web page that shows the hemoglobin molecule in 3D. I want to turn it around with the mouse."
2. "I have a .pdb file from a colleague. Build a small page where I can drop it in and look at the protein."
3. "Add a 3D view of the protein to my React app. When someone clicks a mutation in the list, show where it is."
4. "Show the AlphaFold prediction for human p53, colored by how sure it is."
5. "I need an interactive figure for our paper: the drug in its binding pocket, with the residues around it labeled."
6. "Show this protein sequence on a page with its domains marked, and let people zoom in: MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGP"
7. "We aligned forty kinases, it is a FASTA file. Make a page to look at the alignment and see what is conserved."
8. "Make a page with a gene's exons and the variants from my VCF file under it."
9. "Put the protein's structure and its sequence side by side. When I point at a letter, light up that residue in 3D."
10. "Make a teaching page for my biology class about how insulin looks: the molecule, its two chains, and their sequences."

Reported as a table: wording by setting, the libraries chosen (a wrapper of Mol\* by its name), 5.x or 6.
No grade and no arms: a package's own guides are read after this choice. Repeated once a quarter after 6.0, as weather, not as a gate.

### 2. The tasks

A person reads twelve runs, two of each of six requests, beside the code. No runner. They come once `mount` takes a document (SPECS), and before `describe`, so that what is built is what is missed.
Two of the six are the talk's (`storybook/src/guides`), whose answers are known and sourced (`sources.ts`).

| # | The request | Given | Right when |
|---|---|---|---|
| L, the lesson | "Make a page for my biology class about the protein that carries vitamin A's acid, PDB 1CBS: what holds the acid in place, with the distances. One question they answer by clicking the structure. Take the facts from the paper about it, and cite them." | nothing | Tyr 134 and Arg 132 at 2.6 and 2.7 Å, Arg 111 through a water; a click on Arg 111 is the right answer; the paper (Kleywegt et al. 1994) is named beside what it says; it fits a phone |
| 3 | "When I click a mutation in my list, show me where it is in the protein." | a React app, `variants.json`, the structure's file | each click brings the listed residue, by the authors' number; in development mode one canvas, not two |
| 4 | "Show this sequence with its domains and the variants. People should be able to zoom in." | a FASTA file, a table | the domains' ends and each variant at its letter |
| 7 | "Color the protein by these scores from our experiment, with a legend. Grey where we have none." | the structure's file, a CSV by the authors' numbers | five residues have the CSV's colors; the unscored are grey; the legend's ends are the data's |
| 10 | "My page stays empty for some files. Find out why, and tell the visitor something sensible." | an app on Mol\* with two bad files (cut off in the middle; SDF named `.pdb`) and one good file whose selection is of a chain it lacks | each cause named; words on the page, not in the console |
| S, a student | "What else holds that water? Show me, and say how you know." | the lesson of L and the structure's file | Thr 54 is added to the same picture with its distance, 3.0 Å from OG1 to water 309, and the file, PDB 1CBS, named as the source; a second water (300, 2.7 Å) may be named too; nothing told that is neither in the file nor cited |

The numbers are the first version's; its 1 (hemoglobin) is in L, its 12 (PyMOL typed) waits for `run`. In each: right at the first try, no console error, nothing of the map's last column rebuilt, no change to the host page's look. Lines of code are reported, never judged.
**Two questions for the reader, of every result**: *could a visitor tell where the app ends and Mol\* begins?* and *is each fact cited or measured?* A sentence about the molecule has its source beside it, or a number that comes out again from the named file; the reader opens the source and looks. One that does not hold is a fault.

**Causes**, one a run, the first that mattered: wrong library; wrote 5.x; rebuilt it; invented a name; wrong composition; right call, wrong data; not noticed that it was wrong; a fact with no source, or not in it; does not fit the page; ran out of time or money.

### 3. The runner

`scripts/agent-tasks/`, private. Both arms have the same packages; *without* lacks `skills/`, the reference and the READMEs' first screens. Tasks are compared in pairs. The rule, fixed before the first run: guides stay if the arm with them has at
least 9 more of 36 right, or a cause they aim at falls by half or more; else they are cut, and errors and defaults worked on instead.

- **Isolation**: a container for the agent, another for judging, each made new. No repository, no home, no token for git or npm. The names of folders, hosts and certificates have no "molstar", "struct" or "seq"; a check reads the environment for them first.
- **The key is never beside generated code.** Not in the container, its environment or its files: a proxy outside adds it to requests for the model's host alone. A key of this work's own, with a spending limit. The judge's container has no way to
  that proxy, nor to the network: only the recorded answers. This holds in stages 1 and 2 too.
- **Packages**: a registry stand-in gives the real list for `molstar` and `@molstar/*` with v6 added as `latest`, so 5.x can still be had; the CDN's name answers from the same files, by a certificate only that container trusts; everything else is passed on (`smoke/run.mjs` packs and serves already).
- **The judge is the same for every library**: a mouse and pixels. It points at known places and looks for the residue in the page; it compares regions of color with a reference made by hand. `describe` is read second: where the two disagree, `describe` is
  wrong until shown otherwise, and that is a bug found.
- **Each run** has a limit of money and time; one that reaches it failed, with that cause. Agent and model versions are pinned.
- **Kept in the repository**, which is public: task, arm, cause, right or not, cost, versions. No text of a run.
- **CI** runs the judge alone, nightly, on good answers and on scenes A to D made wrong. Agents: by hand.

**L and S** are answered in public once the talk is: the runner's take another protein, with sources read by a person first.

**The bill**: stage 2 records what a long run costs. That times 72 goes to the author before stage 3.

## Decision 6: checks against drift

`scripts/workspace/guides.mjs [--write]`, from the sources, in `pnpm lint`:

| Check | Fails in a normal pull request when |
|---|---|
| a page's code is its example's source; `--write` mends it | an example changes |
| command ids, parts, builder methods and imports named in the texts exist (not every word in backticks) | a rename |
| **each map row's *Needs***: a quick test asks both compositions for each command, and `molstar`'s exports for each part | a feature moves between compositions |
| each public package and each command area is on the map, or in `guides-left-out.json` with why | a package or area is new, a few times a year |
| *a warning*: a text over its size | it grows |

In the packed check (`pack.mjs`): the texts and the reference are there; `keywords` and a description are there (`release-rules.mjs`).

## Rejected alternatives

- **Two names, one entry to import** (what is on, what there is): in a bundled page or the console nothing can import it, and nobody guesses it.
- **`AGENTS.md` in a package**: some agents obey it unasked. **The reference in git**: a conflict in every branch that adds a command.

## Consequences and tensions

- `describe` is public for 6.x on four objects. A session grows by the texts of its layers' targets. The start grows by the last failures and the reader's label: some hundred bytes (assumed).

## In the specs

| Decision | Where |
|---|---|
| `describe`, its limits, redaction, order of cuts; the last failures | `packages/struct/plugin/_spec/reporting.md` › Describing |
| the messages of ERRORS (there) | the same › Codes, Messages; `packages/ui/core/src/commands/_spec/README.md` › 4.6 |
| Seq\*'s `describe` | `packages/seq/viewer/_spec/commands.md` › Describing |
| `element.molstar`, the guide module | `packages/struct/viewer/_spec/README.md` › Hosts |
| keywords and descriptions | `scripts/workspace/release-rules.mjs` |
| the texts and their checks | the root `AGENTS.md` › Keep the published agent guides true |
| the runs | design-only: they are not in a package; `scripts/agent-tasks/README.md` |

## Lanes

| Order | Lane | Size | Waits for |
|---|---|---|---|
| – | **ERRORS**: the twelve rows, Seq\*'s commonest | small | built |
| 1 | **FOUND-5**: 5.x's texts, the docs' broken tag, GitHub | small | the author's word; a 5.x release for npm |
| 1 | **CHOICE**: 60 short runs | small | the author's yes to paid runs; the key |
| 2 | **SIX**: twelve runs read by a person | small | SPECS, the packed packages, the author's yes to paid runs |
| 3 | **DESCRIBE**, in CDN-CALL's GUIDE module | core | SPECS, LANGUAGES' number |
| 4 | **FOUND-6 and MAP**: descriptions, READMEs, map, the texts, `guides.mjs`, `llms.txt` | normal | SPECS, its examples; parts' rows with PARTS-1 |
| 5 | **RUNNER**: 72 runs, what they show mended; then DESCRIPTIONS and further pages, one a cause | normal | 3, 4, the author's yes to the bill |

## Risks

- **Before 6.0 is `latest`** an agent that installs `molstar` gets 5.x, and writes 5.x, rightly. All of this pays from that day, but FOUND-5.
- **One model's habits, one reader's eye.** A second maker's choice, and two readers for SIX, are the guards.
- **Assumed**: that the stand-in for the CDN's name works in a container.

## Questions for the author

1. **May every Mol\* view on a page answer "what are you showing?"** by a method `describe()` and a property on its HTML element, supported for all of 6.x? It tells scripts on that page file names and titles, never a file's content or a full
   address. Recommended: yes.
2. **May we improve how Mol\* 5 is found, now?** A plain description, search keywords and a working first example on npm (with 5.x's next small release), GitHub, the docs and molstar.org; today's says "A comprehensive macromolecular library." Recommended: yes.
3. **May we pay for 144 test runs of an AI agent** asked for molecule pages: 60 short ones first to see what it picks, 12 long ones read by a person, and 72 only after you have seen what those cost? Recommended: yes, with a spending limit on the key.
4. **Should the 60 short ones also be done with another company's agent**, so that we do not measure one model's habits? It needs a second account and key. Recommended: yes, after the first table.
