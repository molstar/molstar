# @molstar/app-builder-extension

Makes a page that uses Mol\* stand alone: files in, a package out. Pure, the same in Node and in a page. What most
people want is the command over it, [`@molstar/app-cli`](https://www.npmjs.com/package/@molstar/app-cli).

- `dataTable(files, layout)`: the files a page reads, by the addresses it reads them from, as a script to load before
  Mol\*. `structure('1tup')` then draws with no network.
- `inlinePage(html, read)`: the page with its scripts, styles and pictures in it, long scripts compressed.
- `sizeForCode(code)`, `sizeForScene(tree)`: whether Mol\*'s light file is enough (`MolstarScripts`, `StoryScripts`).
- `zipFiles(files)`: a zip of them.
- `templateFiles('app' | 'story', { version })`: readable source to go on from, a file a name; `story` takes the title
  and the address of a document of one's own.
- `exportNote({ hasSteps, molstar, data })`: the same for a page exported from the viewer.
- `noteText({ data })`: what a package says to whoever changes it next (`HOW-TO-CHANGE.md`).

## In the viewer

`export.app` makes a page of the scene as it is: a zip to change or to host, or one HTML file. Snapshots are told as a
story. In the default viewer it is Export › Web page. The page is a start: its words, look and script are yours.

```ts
import { AppExport } from '@molstar/app-builder-extension/struct-plugin';
import { AppExportViews } from '@molstar/app-builder-extension/struct-viewer';

const plugin = await createStructPlugin({ ...DefaultStructPluginSpec(), extensions: [AppExport] });
await createStructViewer(plugin, element, { ...DefaultStructViewerSpec(), extensions: [AppExportViews] });

const made = await plugin.commands.run('export.app', { title: 'Retinoic acid' });
// made.value: { file: { name, bytes }, items, gaps, steps }: nothing is saved by itself
```

Mol\*'s own file for the page comes from jsDelivr, at the version of the viewer. For a viewer with no network, or with a
strict policy, serve it yourself: `AppExport.with({ runtime: 'page' })` reads `page/molstar/`
(`molstar-view.light.global.js`, and `molstar-view.global.js` for a scene with particles) and, for a story,
`page/mvs-story/` (`mvs-story.light.global.js`, `mvs-story.global.js`), each with its `THIRD-PARTY-LICENSES.txt`.
