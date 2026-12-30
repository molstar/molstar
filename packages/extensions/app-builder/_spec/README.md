# App builder

`@molstar/app-builder-extension`: files in, a page that stands alone out. The root entry is pure (Node and a page alike;
`cli/app` is the command over it, its README the guide). This spec is for working on the package.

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
- **Mol\*'s file** is read from `runtime`, else from jsDelivr at `PLUGIN_VERSION`: a page is drawn by the version that
  saved its session. None: the export fails, naming the address (`struct.app.no-runtime`). The dev server
  (`scripts/esbuild/page-files.mjs`) makes the files from the sources as they are asked for; `scripts/deploy.js` puts
  the files in the app's `page/`; only the app's own page reads them there (`apps/struct-viewer/src/index.ts`), an
  embedding has jsDelivr's.
