# molstar

Mol\* in a web page: proteins, nucleic acids, ligands and volumes, with the science done (assemblies, bonds, secondary
structure, chain and residue names), from the PDB, AlphaFold DB or a file of your own.

A whole page, to copy as it is. There is no CSS file to add and nothing to build:

```html
<!DOCTYPE html>
<html lang="en">
  <body>
    <div id="app" style="height: 400px"></div>
    <script type="module">
      import { mount, structure, show, color, label } from 'https://cdn.jsdelivr.net/npm/molstar@6.0.0-dev.1/build/view/molstar-view.js';

      const view = mount('app', structure('1cbs',
        show('cartoon', 'polymer'),
        show('sticks', 'ligand'),
        color('gold', 'ligand'),
        label('Retinoic acid', 'ligand'),
      ));

      // what is shown, or what went wrong and what to write instead
      const { ok, issues } = await view.ready;
      if (!ok) console.warn(issues);
    </script>
  </body>
</html>
```

**All there is**, each part and option with a line on it, is one file beside the module, about 10,000 tokens:
<https://cdn.jsdelivr.net/npm/molstar@6.0.0-dev.1/build/view/molstar-view.d.ts>. Read it whole before writing more than
the page above, and [check the page against it](#check-a-page). What else Mol\* has:
[what to use for what](#what-to-use-for-what).

- **Another scene**: `view.update(structure('4hhb', show('cartoon', 'polymer')))` changes what differs and keeps the
  rest. A click: `view.on('click', (e) => …)`. Done with it: `view.dispose()`.
- **A file of your own**: `structure({ url: './model.cif' })`; its text or bytes, where the page can fetch nothing (a
  preview, a `file://` page): `structure({ data, format: 'mmcif' })`.
- **A MolViewSpec document**: `mount('app', document)`, `document` the parsed `.mvsj` or its address.
- **A scene saved from the viewer** (`.molsx`, `.molsj`): `mount('app', { session: './scene.molsx' })`. Its snapshots
  are steps: `(await view.plugin).commands.run('snapshot.next')`. Change it by commands; parts are not laid over it.
- **A command or a feature more**: `const { Tools, Measurement } = await features()`, then
  `createMount([Parts, MolViewSpec], { features: [Tools, Measurement] })` is a `mount` of your own.
- **Its sequence**, one with the picture in hover, selection and focus: `mountSequence('letters', view)`. Letters alone:
  `mountSequence('letters', 'MPNFSGNWKIIRSENFEELLK')`; a page of only those imports it from `build/view/molstar-seq.js`,
  which has no structure code.
- **Write the exact version**, as above: the files of a range (`@6`) can be of two releases.

## What to use for what

Look here before writing it, or adding a library. "Here" is this file, `molstar-view.js`; a feature is added by
`createMount([Parts, MolViewSpec], { features: […] })`; a package comes from npm. A name with a dot is a command,
`(await view.plugin).commands.run('camera.reset')`. Every part, word and command in one page:
<https://cdn.jsdelivr.net/npm/molstar@6.0.0-dev.1/build/view/molstar-view.md>.

| You need                                                                                                          | Use                                                                                                                                                                                 | It is                                                                        | No need to write                                |
| ----------------------------------------------------------------------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ---------------------------------------------------------------------------- | ----------------------------------------------- |
| a structure in a page                                                                                             | `mount()`, `structure()`                                                                                                                                                            | here                                                                         | a three.js scene, a mesh from atoms             |
| an entry of the PDB, AlphaFold DB, SWISS-MODEL, ModelArchive                                                      | `structure({ entry, source })`, `data.load-entry`                                                                                                                                   | here                                                                         | addresses by hand                               |
| a file of your own: mmCIF, BinaryCIF, PDB, GRO, SDF, MOL2, XYZ                                                    | `structure({ data, format })`, `structure({ url, format })`, `data.load-files`                                                                                                      | here; without a picture `@molstar/io`                                        | a parser                                        |
| an assembly, symmetry mates, the unit cell                                                                        | `structure({ entry, type, assembly_id })`, `structure.set-assembly`, `structure.set-symmetry`, `structure.show-unit-cell`                                                           | here                                                                         | matrices from the file                          |
| one model of an NMR ensemble                                                                                      | `structure.set-model`                                                                                                                                                               | here                                                                         |                                                 |
| a trajectory                                                                                                      | `data.load-trajectory`, `data.add-trajectory`; its frames: `trajectory.play`, `trajectory.set-frame`                                                                                | here; frames: feature `Trajectory`                                           | a loop of frames                                |
| cartoon, sticks, spheres, a surface                                                                               | `show()`, `representation.set`                                                                                                                                                      | here                                                                         | geometry                                        |
| sticks inside a see-through surface                                                                               | two of `show()`, one with `show('surface', 'polymer', { opacity })`                                                                                                                 | here                                                                         | a shader                                        |
| only some chains, no water                                                                                        | `show()` of what you want; `component.set-visibility`, `contents.set-visibility`                                                                                                    | here                                                                         | a filtered copy of the file                     |
| a color, by chain, element or your own choice                                                                     | `color()`, `representation.color-by`, `representation.color`                                                                                                                        | here                                                                         | a color table                                   |
| your own value for each residue                                                                                   | `createMVSBuilder()` with `.colorFromUri()`, `.colorFromSource()`; in a selection's text `words({ values })`                                                                        | here                                                                         | a theme provider                                |
| how sure a prediction is                                                                                          | `structure()` of an AlphaFold DB entry is colored by it; its error matrix: `@molstar/model-archive-extension`                                                                       | here; that package                                                           | the B-factor colors: another scale              |
| residues said in words, by the paper's numbers                                                                    | a text or a place in any part; `words()` for names of your own; `MolScriptBuilder` for what no text says                                                                            | here                                                                         | a search through the atoms                      |
| what was clicked, what is under the pointer                                                                       | `view.on()`                                                                                                                                                                         | here                                                                         | ray casting                                     |
| the tooltip in your own words, more in it at a place, or none (its look is your CSS, of `[data-molstar-tooltip]`) | `tooltip()`                                                                                                                                                                         | here                                                                         | HTML that follows the mouse                     |
| the residues and atoms that were loaded, for a table or a plot                                                    | `view.residues()`, `view.atoms()`                                                                                                                                                   | here                                                                         | a parser of the file                            |
| to light up a residue from a list                                                                                 | `highlight.mark`, `highlight.unmark`, `hover.set`                                                                                                                                   | here                                                                         |                                                 |
| to look at one part and what is around it                                                                         | `focus()`, `focus.set`                                                                                                                                                              | here                                                                         | camera math                                     |
| hydrogen bonds and other contacts, drawn                                                                          | `focus()` with its option interactions; `representation.set` of the type interactions                                                                                               | here                                                                         | distance rules, dashed lines                    |
| a label; a distance, an angle, a torsion                                                                          | `label()`, `distance()`, `angle()`, `dihedral()`; picked by hand `measurement.start`                                                                                                | here; by hand: features `Tools`, `Measurement`                               | HTML over the canvas, lines and sprites         |
| two structures on each other, with the RMSD                                                                       | `superpose()`, `superposition.by-chains`, `superposition.by-tm-align`                                                                                                               | here; commands: feature `Superposition`                                      | an alignment                                    |
| to move or turn a structure                                                                                       | `translate()`, `rotate()`, `transform()`; by hand `move.start`                                                                                                                      | here; by hand: features `Tools`, `Shape`, `Move`                             |                                                 |
| numbers with no picture: contacts, surface area, secondary structure                                              | `@molstar/model/props/computed/interactions`, `@molstar/model/props/computed/accessible-surface-area`, `@molstar/model/props/computed/secondary-structure`                          | that package, in Node too                                                    | distance rules, DSSP, Shrake-Rupley             |
| to cut a structure open                                                                                           | `.clip()` of a document; `clipping.add`                                                                                                                                             | here; command: feature `Clipping`                                            | a shader                                        |
| density, EM maps                                                                                                  | `.volume()` of a document; `data.load-volume`, `volume.set-isovalue`, `volume.set-streaming`                                                                                        | here; commands: feature `Volume`                                             | marching cubes                                  |
| the background, a slow turn                                                                                       | `background()`, `spin()`, `canvas.set`                                                                                                                                              | here                                                                         | an animation loop                               |
| a sequence beside its structure, or alone                                                                         | `mountSequence()`                                                                                                                                                                   | here; alone in `molstar-seq.js`                                              | letters in spans, an index between numberings   |
| an alignment, tracks, a gene, a tree                                                                              | `createSeqViewer` of `@molstar/seq-viewer`, `createSeqSpec` of `@molstar/seq-core/lang`                                                                                             | those packages                                                               | a table of letters                              |
| several chains on one axis, a sequence laid on another, tracks in groups, a ring, a dot plot                      | a SeqViewSpec; how it says each is in the README of `@molstar/seq-core`                                                                                                             | those packages                                                               | a switch between chains, an alignment view      |
| your own sequence view linked to a structure                                                                      | `linkStructure` of `@molstar/seq-viewer/link-structure`                                                                                                                             | that package                                                                 | hover handlers both ways                        |
| the viewer's own panels, one slider or one color of them                                                          | `panels()`, `createStructUi` of `@molstar/struct-viewer/ui`                                                                                                                         | here, not in the script                                                      | a form over the commands                        |
| the whole viewer, with less or more in it                                                                         | `createStructViewerHost` of `@molstar/struct-viewer/host`                                                                                                                           | that package                                                                 | a fork, CSS that hides tabs                     |
| a part no other says                                                                                              | a function that gives parts; `definePart()`                                                                                                                                         | here                                                                         |                                                 |
| what is on, and what there is, in words (you see no picture)                                                      | `view.describe()`; `view.describe({ can: true })`, `view.describe({ can: 'representation' })`                                                                                       | here, and of a sequence                                                      | reading the page's elements                     |
| a feature more                                                                                                    | `features()`, `createMount()`                                                                                                                                                       | here                                                                         |                                                 |
| a picture                                                                                                         | `export.image`                                                                                                                                                                      | here                                                                         | reading the canvas back                         |
| the page sent, opened with no network, or put on the web                                                          | `@molstar/app-cli`: its command packs the page and checks it; [where to put it](https://molstar.org/docs/v6/start/on-the-web/)                                                      | that package                                                                 | a copy of the CDN's files, a server to open it  |
| a video; a model for printing or another 3D program                                                               | `@molstar/video-export-extension`, `@molstar/geo-export-extension`                                                                                                                  | those packages                                                               |                                                 |
| the structure as a file                                                                                           | `export.models`                                                                                                                                                                     | feature `ExportFiles`                                                        | a writer                                        |
| undo; the scene kept and opened again                                                                             | `history.undo`, `session.save`, `session.open`; as MolViewSpec `toMVS()`                                                                                                            | here                                                                         | your own JSON of it                             |
| a story in steps, told in a page                                                                                  | `<mvs-story src="story.mvsj"></mvs-story>`: the scene, its text, its steps                                                                                                          | [`@molstar/mvs-stories`](https://www.npmjs.com/package/@molstar/mvs-stories) | an `iframe` of a viewer, a text beside a canvas |
| its steps in a picture of your own                                                                                | a MolViewSpec document of several scenes: `mvs()`, `snapshot.next`, `snapshot.play`                                                                                                 | here                                                                         | slides over a canvas                            |
| commands typed as in PyMOL, ChimeraX or VMD                                                                       | `@molstar/command-language-extension`                                                                                                                                               | that package                                                                 | a command parser                                |
| membranes, symmetry axes, validation reports, nucleic acid classes, charges and tunnels                           | `@molstar/anvil-extension`, `@molstar/assembly-symmetry-extension`, `@molstar/rcsb-extension`, `@molstar/pdbe-extension`, `@molstar/dnatco-extension`, `@molstar/sb-ncbr-extension` | those packages                                                               | calls to the services                           |
| pictures in Node; CIF to BinaryCIF                                                                                | `@molstar/engine-headless`, `@molstar/mvs-render-cli`, `@molstar/cif2bcif-cli`                                                                                                      | those packages                                                               | a browser on a server                           |
| the page with Mol* and its data in it, to send or to put on the web                                               | `@molstar/app-cli`; a file that your own script reads: `files`                                                                                                                      | that package; `files` here                                                   | a CDN's address, a server for the data          |

**Mol\* does not** dock, fold, design, mutate or build a side chain; simulate or minimize; predict; hold or search a
database; align many sequences; draw 2D formulas; keep files on a server. It shows what a tool for that gives.

## As a plain script

One file with everything, for a page with no modules (a notebook, a page opened from a disk). Its names are in the
global `molstar`. The panels are only in the module.

```html
<div id="app" style="height: 400px"></div>
<script src="https://cdn.jsdelivr.net/npm/molstar@6.0.0-dev.1/build/view/molstar-view.global.js"></script>
<script>
  molstar.mount('app', molstar.structure('1cbs'));
</script>
```

With no sequence viewer, particles or WebGPU in the page, `molstar-view.light.global.js` is the same, a third smaller.

## Check a page

A wrong name or option is found before a browser opens. Put the page's script in a file of its own (`page.js`), get the
types beside it, and this as `tsconfig.json`; it knows the address by its last part, of any host and version:

```sh
curl --remote-name-all "https://cdn.jsdelivr.net/npm/molstar@6.0.0-dev.1/build/view/molstar-{view,mvs,molql,seq}.d.ts"
npx -p typescript tsc
```

```json
{
  "compilerOptions": {
    "noEmit": true,
    "allowJs": true,
    "checkJs": true,
    "strict": false,
    "target": "es2022",
    "module": "esnext",
    "moduleResolution": "bundler",
    "lib": ["es2022", "dom"],
    "types": [],
    "paths": {
      "*/molstar-view.js": ["./molstar-view.d.ts"],
      "*/molstar-seq.js": ["./molstar-seq.d.ts"]
    }
  },
  "files": ["page.js", "molstar-view.d.ts"]
}
```

It says nothing of a page that is right. The plain script's `molstar.…` is checked the same way.

- **An `.html` is not read**: named in `files` it is an error, and `include` passes over it without a word, so a check
  that found nothing may have checked nothing. The script goes in `page.js`, the page has
  `<script type="module" src="page.js">`.
- **A value held in a `const` first** loses what it exactly is (`{ type: 'model' }` is any text to TypeScript):
  `const options = /** @type {const} */ ({ entry: '1cbs', type: 'model' })`, or its type once,
  `/** @type {import('./molstar-view.js').ShowOptions} */`.

## With npm

```sh
npm install molstar@dev
```

`import { mount, structure } from 'molstar'` is the same module, with types, made of the `@molstar/*` packages. Use
those themselves for more than a scene in a page: [the v6 docs](https://molstar.org/docs/v6/).

## Coming from 5.x

| 5.x                                                        | In 6                                                                                                                                               |
| ---------------------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------- |
| `molstar.Viewer.create(…)`, `build/viewer/molstar.js`      | The same file, with its `molstar.css`: the classic viewer. It is not in the two files above.                                                       |
| `mvsStories`, `build/mvs-stories/mvs-stories.js`           | The same file, with its CSS.                                                                                                                       |
| `import … from 'molstar/lib/…'`, the commands (`cif2bcif`) | Packages of their own (`@molstar/engine`, `@molstar/model` …): [migrating](https://molstar.org/docs/v6/start/migrating-from-v5/), or `molstar@^5`. |

Also here: `build/esm`, the classic viewer as ES modules with an import map.

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0, and the untagged `molstar` is still 5.x.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/distributions/molstar>
- Licence: MIT
