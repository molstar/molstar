# App builder

`@molstar/app-builder-extension`: files in, a page that stands alone out. The root entry is pure (Node and a page alike;
`cli/app` is the command over it, its README the guide). This spec is for working on the package.

## Size

One HTML file with all of Mol\* was 10 MB. Two measures, of a small structure (raw file, what a host sends):

| One HTML file              | File    |
| -------------------------- | ------- |
| all of Mol\*, as text      | 10.1 MB |
| all of it, compressed      | 4.5 MB  |
| the light file, compressed | 2.9 MB  |

- **A long script is compressed in the page** (`unpack.ts`: deflate, base64, a small inflater before the first one), the
  others stay to be read. It runs where it stands, before the next one. Why not `DecompressionStream`: it answers later,
  so the scripts after it would run first, and `DOMContentLoaded` be over. Time to the first picture from a disk is the
  same (0.6 s, Chrome).
- **The light Mol\*** (`scripts/esbuild/light.mjs`): the full one's names without the lazy parts that few pages use: the
  sequence viewer (1.9 MB raw), WebGPU (0.85), particles (0.45). Why the same names: a page's code, the types and the
  guides are true of both, and what is missing says so by the full file's name. Why one light file and not one a
  feature: these three are most of what can be left out; every further cut tried (the other languages, volumes, export,
  effects) is under 0.1 MB, and each more file is one more to choose, build and serve.
- **Chosen, not asked** (`sizeForCode`, `sizeForScene`): full where the code names one of the three or the scene has
  particles. A wrong guess to `light` is told as it runs, and by `molstar-app check`; one to `full` costs 1 MB.

## From the viewer

`./struct-plugin` (`AppExport`, `export.app`) and `./struct-viewer` (`AppExportViews`, Export › Web page), each a stub
until it is used: the maker, its templates and the zip are a chunk of the first run.

- **What goes out is a session** (`session.save`, the archive form), its files beside it in the page's table
  (`data/files.js`), with the page around it: `app.js` with `mount` for one scene, `<mvs-story>` where there are
  snapshots. Also for a story that came as MolViewSpec: the viewer keeps no document of what it opened, and what a
  person changed since is only in the session. Who has the `.mvsj` packs that with `molstar-app`.
- **Nothing the session says is rewritten**: a file is in the table under the address the session reads. What the viewer
  holds is not read again; what it does not hold is read through the run's read policy.
- **Made, listed, then saved.** The run saves no file (`effect: 'read'`, beside the lane: the save it begins with takes
  its turn there). Its value lists what is in the package: a person's own file is marked (`isOwn`), an address's
  parameter that looks like a key is named (`keys`), passwords are taken out. The section saves the same bytes on Save,
  and forgets them when the scene, the snapshots or the form changes. Why: whoever has the page can take out all of it,
  so it is said before a file exists.
- **What cannot be drawn is found by trying** (`trial.ts`): a plugin with the page's features and the page's read policy
  opens the session from the packed files alone; what it misses is in `gaps`, with why. Why not a list of what a page
  can draw: it would be a second truth, and stale. A gap does not stop the export.
- **Mol\*'s file** (light, or full for particles) is read from `runtime`, else from jsDelivr at `PLUGIN_VERSION`: a page
  is drawn by the version that saved its session. None: the export fails, naming the address (`struct.app.no-runtime`).
  The dev server (`scripts/esbuild/page-files.mjs`) makes the files from the sources as they are asked for;
  `scripts/deploy.js` puts the files in the app's `page/`; only the app's own page reads them there
  (`apps/struct-viewer/src/index.ts`), an embedding has jsDelivr's.
