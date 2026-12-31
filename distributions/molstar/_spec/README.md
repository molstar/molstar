# `molstar`: its entry and files

`molstar` only composes. A rule of its own is a sign that it belongs in a package.

## Entry (`src/`)

- `start.ts`: what the module and the script both have: all of `@molstar/parts-extension` (`mount`, `structure` …,
  `Parts`), `createMount`, `MolViewSpec`, `version`, `features()`. So a page makes a flavor of its own with no package
  manager. Only names that exist.
- **Its `mount` has the feature `Sequence`**, so `mountSequence('letters', view)` works on a view made the plain way. It
  is imported by its own entry (`@molstar/struct-plugin/features/sequence`): from `/default` every feature was in the
  start (1,685 kB, not 1,181). The band and Seq\* load at the first `mountSequence` (`config.sequence.onDemand`); in the
  script they are 185 kB. The build refuses chunks that import each other: a class was there too late ("S is not a
  constructor").
- `seq.ts`: the module `build/view/molstar-seq.js`, a sequence alone (letters, a SeqViewSpec), no structure code. No
  script of it; the plain script has the fuller `mountSequence`.
- `index.ts`: the module, and npm's entry: with `panels()` too.
- `global.ts`: the plain script. **No panels in it**: alone they are 338 kB gzipped of 3,140, which every page would
  load; `molstar.panels` throws and names the module.
- **Hints name what a page can get** (`import-words.ts`, plugin › Reporting › Codes): `await features()`, not an import
  of `@molstar/…`; what the file has not, its package.

## One global (`join-global.ts`)

Scripts in any order. A name a script really has is put in where there is none or a placeholder. A placeholder (marked
`Symbol.for('molstar.placeholder')`) throws which file has it: `Viewer` (called, `new`, `.create`), 5.x's objects
(`PluginExtensions`, `lib` …, at whatever is read of them), `createView`, `createViewer`, `panels`. An element with the
id `molstar` is `window.molstar` too: never written to, the global is an object of our own over it. Not getters: pages
probe `molstar?.Viewer`. The classic viewer's script makes a new global; it takes the former's names over
(`apps/viewer/src/former-global.ts`).

## Files

- `build/view/molstar-view.js` and `chunks/`: **all it starts with in one chunk, the rest late**. Why: the first picture
  soonest on a slow line, measured in a browser on local files (1cbs, brotli, seconds to the picture;
  `scripts/view-distribution.mjs`):

  | Form                       | no limit | 20 Mbit/s, 40 ms | 5 Mbit/s, 100 ms | 1.6 Mbit/s, 150 ms | requests, kB |
  | -------------------------- | -------- | ---------------- | ---------------- | ------------------ | ------------ |
  | as it splits (246 files)   | 0.41     | 1.59             | 4.82             | 12.7               | 362, 1,759   |
  | the same, imported at once | 0.41     | 1.59             | 4.80             | 12.7               | 362, 1,760   |
  | one file                   | 0.49     | 1.54             | 4.61             | 13.2               | 1, 2,416     |
  | **one and late ones**      | 0.44     | 1.58             | 4.24             | 10.4               | 61, 1,488    |

  About 15 merged files did not run (a cycle between them).

- **`build/view/first-picture.json`**: the files that a scene's first picture loads, the module's own first, for a page
  to name (`<link rel="modulepreload">`; `molstar-app pack --layout modules` does). Why: the late ones are else found in
  waves; named, the picture is there 0.5 to 0.8 s sooner at 10 and 30 Mbit/s, 2 s at 1.6, with nothing more to load.
  Made by each build from `first-picture.json` beside `budgets.json`, the late modules by their sources, which
  `node scripts/first-picture.mjs` records in Chrome; the build fails where one of them is gone. **It has no graphics
  backend, no particles and no `@molstar/struct-plugin/default`**: the build fails where one comes in (`NotFirst`,
  `scripts/view-distribution.mjs`). Why: one import of `/default` in the parts' scene loaded every feature and both
  backends for each picture. Of particles their list is there still: selections and themes name its type.
- **`build/view/first-picture-backends.json`**: what it loads besides, `webgpu` and `webgl`, by what the browser has
  (`navigator.gpu`), which only the page knows: `molstar-app` writes a line of script that names one. Measured in Chrome
  (1cbs, gzipped, `mount('view', structure(…))`): 1,843 kB in 87 files with WebGPU, 1,795 in 86 with WebGL2, from 2,082
  in 109 with either; at 10 Mbit/s, 40 ms, the picture some 70 ms sooner.

- `build/view/molstar-view.global.js`: one file, since a second cannot be found from a zip or a disk.
- `build/view/molstar-view.light.global.js`: the same names without the sequence viewer, particles and WebGPU (2,129 kB
  gzipped, from 3,180): `scripts/esbuild/light.mjs`, why in the app builder's `_spec`, Size.
- **`jsdelivr`, `unpkg`** in `package.json` name the plain script: an address with no path (`npm/molstar@6…` in a
  `<script src>`) would otherwise be npm's entry, whose imports no page can follow.
- `budgets.json`: gzipped kB of what each starts with; the build fails over it. Loose, raised without asking.
- `build/viewer`, `build/mvs-stories`, `build/esm`: 5.x's paths, whole files, unchanged (`smoke/pages`).
- `lib/*` of 5.x: one file whose name and error say where it went. Why a file, not no export: a bundler and Node then
  say that, not "not exported"; it types nothing, so it harms no type check.

## Types (`scripts/view-types.mjs`)

For an agent or a person with an address and no npm: the types beside the module, rolled up from the packages' real ones
by the build (`scripts/workspace/types-rollup.mjs`), doc comments kept, no import of `@molstar/*`.

- **Files**: `molstar-view.d.ts`, enough alone to write a page; `molstar-mvs.d.ts` (the document's builder),
  `molstar-molql.d.ts` (`MolScriptBuilder`), each named where the first imports it, with what is in it and when to read
  it; `molstar-seq.d.ts`. Why apart: the first is read whole, about 10,000 tokens, and the two are three times that. The
  plain script has the first: `export as namespace molstar`.
- **The roll-up refuses what it does not understand** (`declare global`, `declare module` of a type that is here, also
  in a file imported for that alone; a form of statement, a clash of two modules, a name of the language, an unresolved
  name, a stop never reached), and never leaves out in silence.
- **Stops**, all in `view-types.mjs`, each with why: where the engine would come in, a small interface with a word on
  where the full types are (npm). `Commands.run` gives one shape, not a union: a page's check is not `strict`, and
  without it a union does not narrow.
- **TypeScript 7 has no program API** (its package exports its version, the rest is `unstable/*`), so the reading is
  `vite`'s `parseSync` and the checks run `tsc`.
- **Found without being told**: the first lines of the three `.js` name the file (`@ts-self-types`, the README's
  address); so does the console's one line (`setImportWords(words, typesAt)`), and the README's first screen. Not a
  part's thrown error: `parts` imports no plugin code, and names the nearest option already.
- **Checked in the build** (`scripts/view-types-check.mjs`): names both ways against what the module exports; each file
  compiles alone, `skipLibCheck: false`; what is cut agrees with the packages' types; the README's `tsconfig` finds
  nothing in its pages, by the module and by the script, and finds each of the slips put in them; a page of lines that
  are right (`Lines`) is let through; `budgets.json`. **A right line refused is worse than a slip let through**: an
  agent then rewrites what worked.

## Reference (`scripts/view-reference.mjs`)

`build/view/molstar-view.md`: the parts and calls from `molstar-view.d.ts`, the words a text may have, the commands from
the plugin's catalog with their arguments and the feature to add for them. Made by the build, never kept in git, so it
cannot be stale.

- **What an argument is comes from the command as it runs** (`plugin.commands.catalogue()`), so a list is the one it
  refuses by; its row in `StructCommandTable` has to have the same names, or the build fails. One of a few is written
  where it stands, a long list once under Values, with the color themes and representations. A format is told with the
  feature that reads it, a level with what it is of.
- **No line for a command made for one preset or style** (`structure.apply-preset.*`): its value is told at the command
  that takes them all, checked by the build. A viewer's own commands (`settings.*`, `storage.*`) are marked so.
- **One source with `describe({ can })`**: the words, themes, representations, settings, behaviors and the way an
  argument is written come from `@molstar/struct-plugin`'s `reporting/can.ts` (plugin › Reporting › Describing). Beside
  them the file has what only the types say: the parts' lines, an argument's type, a line on each setting.
- **Mol\*'s own words (`ligand`, `water`) come before PyMOL's**, from `BuiltInKeywords`: they are what most pages say.

## Map (`scripts/view-map.mjs`)

The README's "What to use for what". **Only names that exist, and all that exists**: the build fails on a call, option,
command, feature or package of a row that is not there, on a command whose feature the row does not say, on an option of
another call, and on an export, command or package that is neither on the map nor in `Left`, with why. An element
(`<mvs-story …>`) is looked for in the types of the row's package, its attributes too, and has its closing tag. A stale
line of `Left` fails too. A new one goes on the map, or there; a new command in an area left off (`camera.*`) too, by
the list in `Known`. `MolScriptBuilder` is on it as a place no text says.

## Checks

`src/_test/entry.test.ts` (the README names this version exactly; each line of code in it and in the docs is in
`_test/readme-lines.ts`), `pnpm -C distributions/molstar run typecheck:test` (those lines, by type; in CI);
`node smoke/run.mjs pages`: the README's own pages, both script orders, a view's sequence and letters alone, `molstar`
and `molstar/lib/…` by name, a feature and a panel by the module, no server to reach, against the packed tarball.
