# Standalone apps: a person's own app, packed with Mol\* and its data

## Intent

An agent writes an app: its own HTML, UI, scripts and styles, with Mol\* in it. A command helps it make that app stand
alone: a folder, a zip or one HTML file that holds everything it needs, to put on any static host, send to somebody or open
from a disk. No CDN, no archive and no server of ours has to be there later. The agent calls the steps it wants; one call
does them all.

**The app is the thing packed; Mol\* is a part of it** (the author, 2026-12-30: "i would like the agent to be able to
combine things with custom UI and scripts too, not just rely on the parts. the parts should be extension of the app, and
not necesarily the whole app"). Parts, a MolViewSpec document, a story, a scene saved in the viewer and plain commands are
pieces an app may use, together or not at all. A page that only tells a story is one template.

The Struct\* viewer makes the same thing: a scene with its snapshots, exported as an app. What it writes is a folder of
readable source plus data, so a person's agent can go on from it.

## Precedents

- **`molstar` from a CDN** (`distributions/molstar`): taken whole, its names and both files (`molstar-view.js` with
  chunks, `molstar-view.global.js` in one). An app keeps importing it as the README says; packing changes the address.
- **`MVSData.toMVSX`**: taken, a document with its files in one archive. Not enough: it reads the nodes' `url` and `uri`
  only (not a text's pictures and sounds, nor the animation), and stops at the first file that fails.
- **`<mvs-story>`**, `apps/stories-viewer`: taken, how a story looks; `.molsx`: how the viewer saves a scene with steps.
- **`@molstar/video-export-extension`**: taken, its shape: a pure entry for Node, a lazy Struct\* entry over it.
- **A bundler (Vite)**: not replaced. Where an app has a build, its output is what is packed.

## Decision

### 1. An assistant to the agent, not the owner of the app

The author (2026-12-30): "it should be more like an assistant to the agent, than the "full solution" (although a "full
solution" should "work too")". So `@molstar/app-cli`, the command `molstar-app`, is small steps, each of use by itself on
an app it knows nothing of. The agent keeps its files, its layout and its build.

| Step | What it does | What it touches |
|---|---|---|
| `runtime <folder> [--layout file\|modules] [--story]` | Mol\*'s files copied there, with their licences; prints the lines that load them | that folder |
| `data <folder> <entry, address or file>…` | the files read and written with their table (§3), and those that a document (`.mvsj`, `.mvsx`) names; `--record <page>`: those it reads as it runs | that folder |
| `check <page or folder>` | opens it in an installed browser with the network off: what it asked for, what failed, whether it drew; for each thing missing, the step to run | nothing |
| `zip <folder>`, `inline <page>` | a `.zip`; one `.html` | the file it writes |
| `new <folder> [--template app\|story] [--scene <file>]` | readable source to go on from | a new folder |
| **`pack <app> -o <out>`** | the full solution: bundle (§2), `runtime`, `data`, then a folder, a `.zip` or an `.html`. `<app>`: a folder with an `index.html`, an `.html`, a built `dist/`, or a scene alone (`.mvsj`, `.mvsx`; `.molsx` with stage 3), which gets the story template | `<out>`; never the app |

- **`pack` is only the steps in order**: no option that a step lacks, so where it does not fit an app, the agent takes the
  steps and does the rest itself. A step changes nobody's HTML or code: it prints the line to write.
- **`check` is for any page**, packed by us or not. Why: it is what an agent cannot do alone, seeing no picture.
- **Each step says what it did**, file by file with its source and size, and what is left to do; `--json` for an agent. Exit
  codes as `seq-render`'s. A step that fails writes nothing, and none writes over what it did not make: a package's mark lists its files with their hashes, so one made again replaces those alone, and one that somebody changed stops it. Why: a package's folder is a checkout with a `CNAME`, or where a colleague's agent went on from `source/`.
- **`check` needs a browser** (Chrome, Chromium or Edge, found where they are installed, or `--browser <path>`; driven by its own protocol, so nothing is installed for it); without one it says so, and that is not a pass.
- The steps are functions too (§8), for an agent's own build script.
- Not `pack` as the command's name: `particle-pack` is taken, and means something else.

### 2. The app's code (`pack`)

Only `pack` touches code, in the copy it writes. An app with a build, or an agent that prefers its own, needs none of it.

- **No build of its own**: `pack` bundles its scripts and styles (esbuild, a dependency of the CLI alone): TypeScript,
  local modules, npm packages. The HTML stays as written but for the addresses changed.
- **How much of Mol\* is the app's choice, by what it imports** (the author, 2026-12-30: "for many cases, we don't need the
  "full struct* composition""):

  | The app imports | It gets | One file, gzipped (measured) |
  |---|---|---|
  | `molstar`, or its CDN address | the ready-made file, copied: nothing to install, everything `mount` may need | 3.1 MB |
  | `@molstar/parts-extension` | parts and documents, bundled: no sequence band, no AlphaFold extension | 2.2 MB |
  | `@molstar/struct-viewer/canvas` and features by name | a canvas, a minimal plugin and what it names, bundled | 1.8 MB, minimal |

  No flag for it: the import says it, and `pack` prints what each costs. The packages come from the app's `node_modules`.
  Bundling takes seconds. One copy only: an app that mixes the first with the others is told.
- **The version**: the CLI's own. An app that names another is told; `--molstar <folder>` gives that one.
- **A built app** (`dist/`) keeps its bundle, Mol\* in it. Only its data and outside addresses are packed. This is the way
  for an app over `@molstar/*` packages: its own plugin composition, the viewer's panels, React.
- **Files that code or a tag names** (`img.src = '/logo.png'`, `srcset`, a worker) keep their place, or go into the page of one file; an address from a site's root is made relative. What cannot be packed is told.
- **A top-level `await` works**: the bundle is an ES module's text in an `async` function, as a classic script has none.
- An outside script, style, font or picture named in the HTML or CSS is brought in too; one that cannot be is said.

### 3. The data: a table of files

A packed app says `structure('1tup')` as before, and is given the file it has with it. **Files are packed by the address
they were read from**: `https://www.ebi.ac.uk/…/1tup.bcif` → the bytes. The table is put in the page before Mol\* starts.

- **An asset manager of our own, no change to core** (the author's question, 2026-12-30): `PackedAssets`, a
  `DefaultAssetManager` whose `resolve` gives the packed bytes for an address in the table and asks the network for any
  other. `createStructPlugin` takes a manager today (`options.assets`); the tests' own fixtures are read by one like it.
  `packedAssets()` puts it over the manager a page has where there is a table, so `mount`, the canvas and the viewer read packed files with nothing said; `createStructCanvas` takes `assets` too. `createMount` does not: it would bring the manager's types into `molstar`'s one file of types. `<mvs-story>` has it with STORY-SCRIPT.
- So it holds alike for parts, documents, stories, sessions, commands, a theme's data and a text's pictures. Why not rewrite
  the app's code to `data`: an entry's defaults (its assembly, a prediction's colors) go by its id, and a computed id
  cannot be rewritten.
- **The read policy stays outermost**, as over any manager: it judges the address named, then the table answers. The table
  is the page's own word, set before the start; no document, session or address can add to it.
- **A relative address from a disk** (`./my.cif`) is refused by the policy before a manager is asked (tried). With a table the policy's `base` is `https://packed.invalid/`, which stands for the page's folder, so the table answers for it; without one a disk page reads no file.
- **An app's own `fetch('./table.json')`** is not Mol\*'s. In a script that `pack` bundles, in either layout, `fetch` reads the table first, so it runs from a disk as it is written; a classic script asks `molstar.files.get('./table.json')`, and `check` says so.
- **What to pack**: `data` takes what the agent names, for it wrote the app and knows; what documents and sessions name; and,
  by `--record`, what the app read as it ran once in a browser. `pack` adds the literal entries and addresses in the code.
  What a script computes is not found by reading it; `check` is what proves it whole.
- A streamed volume and a particle pack read by ranges are not packed: said, with what to do.

### 4. The layout: one file or modules

Chosen apart from the composition (the author, 2026-12-30: "we should be able to choose between both 1 file and modules");
each composition of §2 comes in either.

| Layout | Opens from | First load, gzipped (measured, ready-made Mol\*) | For |
|---|---|---|---|
| `--layout file`: Mol\* in one script, data in a script; an `.html` output has it all in the page | a server and a disk | 2.1 MB (light; 3.2 full) and the data | giving to somebody, any host |
| `--layout modules`: Mol\* in chunks loaded as needed, data as files | a server only | 2.2 MB to the first cartoon | a site with visitors |

- **One file is light and compressed** (the author, 2026-12-30: "the single html export is 10MB of JS. This is way too much
  to include everything all the time"): 2.9 MB; how and why in the app builder's `_spec`, Size.
- **`file` where nothing is said**, and `pack` prints the other with its size. Why: a zip is unpacked and double-clicked, and
  a browser refuses ES modules and `fetch` from a disk (tried). Its data is base64 in a script: a third more raw, little
  of it left gzipped.
- **The steps take the same choice**: `runtime --layout …`, `data --layout …`.
- **`panels()` of the ready-made Mol\* is in the modules only**: `pack` refuses it in `file`, naming `--layout modules`.
- Zipped: 2.4 MB a story, 3.2 MB an app with parts, 4.2 MB modules, each with a 0.3 MB structure.
- **`<mvs-story>` gets a one-file script** (`@molstar/mvs-stories`, `build/mvs-story.global.js`, 2.3 MB gzipped; built once
  to try, it ran). An app that uses both it and `mount` carries two copies of Mol\*, 5.4 MB: said by `pack`.
- **The licences** go with it: Mol\*'s, its third parties', and those of what the app's bundle brought in.
- **A note for the next agent** in the open, as [rulings](../execution/agent-guides/drafts/rulings.md) has it for a lesson: with the source
  kept in the package (`source/`, on by default, `--no-source`; never dotfiles or keys, and of a page given alone only what it uses, for the folder around it may be Downloads), a student's or a colleague's agent can go on from it.

### 5. Out of the viewer

Export, **Web page** (named so by the author, 2026-12-30; the name may change): a scene and its snapshots as a zip or an `.html`.

- **What comes out is an app: a script and its data**, bound by no format of ours (the author, 2026-12-30: "the point is the
  pairing of the custom script + the parts. so we are much less bound by constrains of the existing "schemas""). The script
  is short and readable, and is where an agent goes on: a UI, parts over the scene, commands. A story goes out as a
  session too, also one that came as MolViewSpec. Changed while building (it was "a story that came as one goes out as
  one"): the viewer keeps no document of what it opened and writes no MolViewSpec, and the person's changes are only in the
  session; who has the `.mvsj` packs it with `molstar-app`.
- **What was made by hand in the viewer is data beside the script**, a session file: Struct\* saves any scene so today, with
  its steps and texts. The app opens it and builds on it; nobody writes or reads it by hand.
- **The files a session read by address go in the page's table, beside it** (Files, above): `pack` of a session and the
  export both put them there. Changed while building (it was `session.save` with `hold: 'all'`): the table does it with no
  change to the session, and a session that says what an `https:` address holds would let any file somebody opens decide
  what the viewer reads there afterwards.
- **The session keeps its story's title** (it was lost).
- **A session is a scene an app can show**: `mount('app', { session })`, and `<mvs-story>` opens one. Then an exported
  scene can stand in a UI of one's own, its steps by `snapshot.next`, and is not only a fixed page.
- **What the page's plugin cannot draw** (an extension's cells) is said before the save, by name, not found out later: a second
  plugin with a page's features opens the session from the packed files alone, and what it misses is listed.
- **Before the save, a list of what goes in**: the files, with a person's own marked and an address with a key named. Why: a
  session made to keep is made to give away here.
- **Lazy, and light**: the maker and its panel load at the first press. Mol\*'s file for the page is not in the viewer's
  bundle (a page bundles nothing, so an export has the ready-made one): it is fetched then, from beside the viewer (its deploy copies it), or from the CDN at the exact version for
  somebody's embedding (`runtime`, theirs to set). It is the only thing fetched.

### 6. Where to put it

The author (2026-12-30): "give users pointers to where they can host things, like github pages etc". One docs page, "Put it on
the web"; `pack` and the viewer's export end with its address and two lines of it. Limits read from each host's docs on
2026-12-30; the page links to them, since they change.

| Where | Good for | To know |
|---|---|---|
| nowhere: mail, a chat, a shared drive | one person | `--layout file`; many mail systems refuse an `.html`, so the zip |
| GitHub Pages | a page that stays, a course, a paper | a public repository on the free plan; a site at most 1 GB; a file added in the browser at most 25 MiB; not for a shop |
| GitLab Pages | the same; a university's own GitLab | can be limited to the project's members |
| Netlify Drop | the quickest: a folder dropped on a page | an account to keep it |
| Cloudflare Pages | a site with visitors | a folder or a zip dropped; a file at most 25 MiB, 1,000 files by dropping |
| one's institution's web space, any static host | what is there already | a folder copied |
| Zenodo, with the paper | a citable copy to download, beside a live one | does not run the page; at most 100 files a record, so the zip |

**What we would pick**, said first on the page, the table after it (our advice, the author may change it):

| You want to | Pick | Why, and what to watch |
|---|---|---|
| show one person, today | the zip, sent | nothing to set up, not public; say "unzip it, then open `index.html`": opened inside the zip it finds no files |
| show a few people a link, today | Netlify Drop | no `git`; whoever has the link sees it |
| a class or a lab page that stays | GitHub Pages, `--layout modules` | free, its history kept, others can improve it; public: no unpublished structure |
| students on slow or no network | the zip, in the course system | read once, then it works offline; try it on the room's computers |
| go with a paper | GitHub Pages for the live page, Zenodo for the copy | links die, a DOI stays; put the DOI on the page and the version in both |
| something not published yet | the zip, or the institution's own GitLab with access limited | an address nobody was told is still public |
| many visitors | Cloudflare Pages (it now points new sites to Workers, the same folder), `--layout modules` | a third less until the first picture; look at the size of the data first: BinaryCIF, only what is shown |

And whatever is picked: open it once on another machine and on a phone; name the source of the data and its licence on the page;
keep the source folder, for the package is made again from it, not mended by hand.

- **What we make fits them**: every address in it relative (a project's page is in a subfolder), `index.html` at the top,
  no name starting with `_`, a `.nojekyll` for GitHub. `pack` names a file over 25 MB.
- **The guide has the steps for GitHub Pages in full**, by the browser alone and by `git`; the others in a line and a link.
- **We upload nothing**: publishing is the person's act. The page tells an agent to ask first, and says that a public host
  shows the data, and the source kept beside it, to anybody.

### 7. The guides, in Storybook

The author (2026-12-30): "part of this should be more guides in storybook for this too". In the form of the first one, *Building an
app with Mol\* and an agent* (`storybook/src/guides/`): slides, one live app beside them that grows with them, each step a request
to an agent and what came of it.

| Guide | The situation | The live app, and what each slide adds |
|---|---|---|
| **An app of your own around a molecule** | a lab wants its variants looked at, not a viewer | a table of p53's variants: a row lights its residue; a filter of the app's own; a plot by position; a click in the picture finds the row. Parts beside plain scripts, commands where no part says it |
| **Send it, or put it on the web** | an exhibit for a school's open day (`examples/hemoglobin-exhibit`) has to run in a hall with no network | `check` finds what it still reads; `pack`; the zip opened with no network; one file or modules, both sizes; GitHub Pages step by step; which host for what (§6) |
| **A page that opens fast** | a small picture in a page that has to be quick | a still in front, Mol* when it is asked for; then the three ways in (`molstar`, the parts, a canvas), chosen by how one works, their sizes close |
| **A presentation with live molecules** | a talk about a drug and its resistance (`examples/imatinib-talk`) | ten slides in HTML: drawings, charts, one Mol\* picture that six of them share; a still for each, for the wait and for a PDF; one file for the room |
| **From the viewer to an app** | a scene with steps, made by hand | exported; opened; its steps by buttons of one's own; a part laid over it |

- **In the sidebar** under "Build with Mol\*": "Making an app", "Publishing" and "Templates". A guide goes by what its
  reader is doing; "Guides" said only what the pages are.
- **"Templates"** beside them, no slides: each template of `new`, live, with the line that writes it, the files to change
  first and a request to begin with. The templates are written and packed as Storybook is built.
- **What a slide shows is real**: its code the example's own source, its size read from the build, its package made by the CLI as
  Storybook is built and there to be downloaded. So a guide cannot say what the command no longer does.
- **Designed from its first version** (the author, 2026-12-30: demos "should look nice and professional from the get-go"): real
  content, a layout, type and colors chosen for it, looked at on a desktop and a phone before it is shown. So are the
  templates of `new`. A bare page is for tests, and stays out of what is shown.
- **A lesson has sources**, as [rulings](../execution/agent-guides/drafts/rulings.md) has it: the variants' data and each fact cited.
- **The frame is shared**: the slides, keys, notes and address of the first guide become one frame; a guide is its slides and its app.
- **The first guide's slides on the one HTML file** say that Mol\* comes from a CDN: they gain the packed way and lead to the second.
- The docs page (§6) is for looking up; the slides are the way through. The same example, not the same text twice.

### 8. Where the code is

| Package | What |
|---|---|
| `@molstar/app-builder-extension` (new) | `.`: files in, package out: the table, the forms, the templates, the zip; pure, in Node and a page. `/struct-plugin`: `export.app`, lazy. `/struct-viewer`: its place in Export |
| `@molstar/app-cli` (new) | the steps and `pack`: esbuild, the disk, the browser |
| `@molstar/mvs-builder` | every address a document names, its texts and animation too; one that fails is told, not thrown |
| `@molstar/struct-viewer` | `assets` in `createStructCanvas` |
| `@molstar/struct-plugin` | `PackedAssets`; the title in a session; what a session reads (`sessionReads`); a session as a scene |
| `molstar`, `@molstar/mvs-stories` | `molstar.files`; the element's one-file script |

One maker for both, so an app from the viewer and one from the command are the same thing.

## Defaults

A step does what it is told, and no more. `molstar-app pack my-app -o my-app.zip`: one file of Mol\*, minified, source kept, all that was found packed. A file that could not be
read fails the run; `--allow-network` lets it stay outside, listed.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| layout | `file` | opens anywhere | `modules` |
| composition | what the app imports | the app knows what it needs | §2 |
| what is missing, in `pack` | fails | "standalone" has to be true | `--allow-network` |
| `--record` | off | needs a browser, runs the app | on |
| source kept | on | somebody goes on from it | `--no-source` |
| `runtime` (viewer) | beside the viewer, else the CDN | no size in the viewer | a host's own address |

## Rejected alternatives

- **A story format that grows a UI** (buttons, panels in MolViewSpec): a second, weaker HTML. An app has HTML.
- **A template with slots** as the way in: fine as a start, wrong as the bound. `new` writes source, then leaves.
- **A service worker** as the table: none from a disk.
- **Only the chunks an app used**: smaller, but which are used depends on the visitor's GPU and presses. The whole folder.
- **A server that packs**: a person's data would leave their machine.

## Tensions

- **An app in one file starts slower** than a CDN page (one 3.1 MB file, no lazy parts). Carried: `modules` is for sites.
- **Steps or one call**: two ways to the same end are more to learn. Settled: the guide shows `pack`, then `check`; what `check`
  says names the step.
- **`--record` runs the app's code**, and `pack` bundles it: the person's own code, on their machine. An app from a
  stranger is packed as it would be opened: `pack` runs none of it without `--record`, and reads no file outside its folder
  unless named.
- **A packed app does not update.** By design; its version is in the page.

## In the specs

| Decision | Where |
|---|---|
| the table, its reads, the policy over it | `plugin/security` › Packed files |
| the steps, their options and exit codes | design-only: said by `cli/app/README.md` and `molstar-app --help` |
| the export from the viewer | `packages/extensions/app-builder/_spec` › From the viewer |
| stage 4 | design-only: the lanes that build them write the rows |
