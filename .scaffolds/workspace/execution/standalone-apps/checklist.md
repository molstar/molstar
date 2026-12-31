# Checklist: standalone apps

- [x] GATE 0: the design and its open questions; the draft agreed into `design/`

Stage 1: an app, packed

- [x] **FILES** (normal) `PackedAssets` over the table, `assets` in the canvas, the policy outermost;
      a relative address from a disk; entries, an AlphaFold DB index,
      documents, pictures, sessions each read from it with no network; a document cannot add to it; `molstar.files`
- [x] **MAKER** (normal) `@molstar/app-builder-extension`: one file, one `.html`, modules; text safe inside a script; licences;
      zip; the same in Node and a page
- [x] **STEPS** (normal) `@molstar/app-cli`: `runtime`, `data`, `zip`, `inline`: each alone, on an app not made by us; what it
      did and what is left, in words and `--json`; nobody's HTML or code changed
- [x] STEPS: `check` in an installed browser, the network off, for any page; each thing missing names the step to run; no
      browser is no pass
- [x] **PACK** (normal) the steps in order over a folder, an `.html` and a `dist/`: TypeScript, local modules, npm packages,
      styles, top-level `await`, `molstar` by name and by CDN address; no option that a step lacks
- [x] PACK: `--layout file` and `modules`; the composition by the imports (`molstar`, the parts, a canvas with features),
      each in either layout, its size printed; two copies told
- [x] PACK: fit for a static host: relative addresses, run from a subfolder, `.nojekyll`, a file over 25 MB named
- [x] PACK: literal entries and addresses found; a missing one fails, `--allow-network`
- [x] both packages in `inventory.json`, the root `tsconfig.json`; `check:workspace`, `version:check`
- [x] an app packed and opened from a disk in Safari and Firefox by hand
- [x] **SLIDES-1** (normal) the guides' shared frame; "An app of your own around a molecule" (its app in `examples/`, its data cited)
      and "Send it, or put it on the web", the package made by the CLI in the Storybook build
- [x] EVAL-1: the five tasks, the hidden judge and the runner ([eval](eval/README.md)); an untouched app fails, a right answer passes
- [x] **EVAL-1** (normal) a round, asked for first: Haiku and Sonnet, three runs each; what they stumbled on
      fixed in defaults and words first
- [x] GATE 1: the p53 app packed, opened by the author (2026-12-30): passed; asked for an easier way back from a residue, done

Stage 2: stories and templates

- [x] **ADDRESSES** (normal) every address of a document (texts, on-load commands, animation); each failure told
- [x] **STORY-SCRIPT** (small) `build/mvs-story.global.js`, its budget; `<mvs-story>` reads packed files
- [x] **TEMPLATES** (normal) `new` with `app` and `story`; a scene alone given to `pack`; the note for the next agent; `source/`
- [x] TEMPLATES: `data --record`
- [x] GATE 2: the templates, desktop and phone, light and dark (2026-12-30): passed, Safari and Firefox too; asked for the
      loading message in its place, an icon in each page, the templates in the Storybook's guides, done

Stage 3: out of the viewer

- [x] **HOLD** (core) a session opened with no network: what it reads is in the page's table (design §5, changed from
      `hold: 'all'`); the title kept
- [x] **SESSION-SCENE** (core) a session in `mount` and in `<mvs-story>`; its steps by command
- [x] **EXPORT** (normal) `export.app`, its place in Export, lazy; what goes in and what cannot be drawn, said before
- [x] EXPORT: the runtime's file beside the viewer (`scripts/deploy.js`), the CDN's for an embedding, `runtime`
- [x] GATE 3: a scene exported, then changed by an agent (2026-12-30): passed ("let's do all 5"); asked for a smaller page:
      LIGHT, done (10.1 to 2.9 MB)

Stage 4: told

- [x] **GUIDE** (normal) the map's row, READMEs, the docs page, the changelog; the lesson of the storybook packed
- [x] **SLIDES-2** (normal) "Only what the app needs", "From the viewer to an app"; the first guide leads to them
- [x] **SLIDES-3** (normal) the first guide made again as "A lesson about vitamin A, one request at a time": an app of
      `examples/`, packed; third in the list
- [ ] SLIDES: the author's eye: each guide by its slides alone, desktop and phone
- [x] **HOSTS** (small) "Put it on the web": what we would pick for each case first; GitHub Pages in full, the others in a line and a link, limits read again; what
      `pack` and the export say at their end
- [x] **SMOKE** (normal) from packed tarballs, an app packed and run with the network off
- [x] **EVAL-2** the novice pass: the tasks again with the guide, and two unseen; Haiku and Sonnet
- [x] **the fix lane** its failures
- [x] **FIND** what there is, looked up before it is written again: `molstar-app find`
- [x] **the measurements** against the plan's budgets
- [ ] GATE: last
- [ ] FINALIZE
