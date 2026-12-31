/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What typical compositions of Struct* weigh in one file: the numbers of the docs' and Storybook's "Viewer size" pages.
// Each is bundled for the browser from the sources, minified, production, with every lazy part inlined: what a person
// has who saves the page as one file. A hosted page fetches the lazy parts as they are used (`sizes.mjs`, `load.mjs`).
//
//   node packages/struct/_measure/compositions.mjs              the compositions
//   node packages/struct/_measure/compositions.mjs --features   what each feature and extension adds to a viewer
//
// No bound is judged here (`sizes.mjs` and the app's `budgets.json` have them): run it when the pages are written again.

import { build } from 'esbuild';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { promisify } from 'node:util';
import { gzip } from 'node:zlib';

const root = join(dirname(fileURLToPath(import.meta.url)), '../../..');

/** A viewer with the minimal features, those named of `@molstar/struct-plugin/default`, and `more` (a source's lines). */
const viewer = (features, more = '') => `
  import { createStructPlugin, MinimalStructPluginSpec } from '@molstar/struct-plugin';
  ${features.length ? `import { ${features.join(', ')} } from '@molstar/struct-plugin/default';` : ''}
  import { createStructViewer, DefaultStructViewerSpec, domCanvasHost, domPorts } from '@molstar/struct-viewer';
  ${more}
  export const make = async (element) => createStructViewer(
    await createStructPlugin({ features: [...MinimalStructPluginSpec().features, ${features.join(', ')}] }, domPorts()),
    element, DefaultStructViewerSpec(), { canvasHost: domCanvasHost });
`;

/** Each composition: a file of the repository, or a source resolved where the packages are. */
const Compositions = [
  { name: 'the app: every feature and extension', file: 'apps/struct-viewer/src/single.ts' },
  { name: 'every feature', code: `export { createStructViewerHost } from '@molstar/struct-viewer/host';` },
  { name: 'own viewer, with rings (the example)', file: 'examples/struct-own-build/src/viewer.ts' },
  { name: 'own viewer', code: viewer(['Selection', 'Focus', 'Hover', 'Sequence']) },
  {
    name: 'one panel over the canvas',
    code: `export { createStructCanvas } from '@molstar/struct-viewer/canvas';
      export { createStructUi } from '@molstar/struct-viewer/ui';`,
  },
  { name: 'a scene in a page', code: `export { createMVSBuilder, mount } from '@molstar/struct-viewer/mount';` },
  { name: 'the canvas alone', code: `export { createStructCanvas } from '@molstar/struct-viewer/canvas';` },
];

const Base = ['Selection', 'Focus', 'Hover', 'Sequence'];
/** What a viewer may have besides: features by name; sequence parts. */
const Added = [
  ['Volume'],
  ['Particles'],
  ['Mvs'],
  ['Animation', 'Trajectory'],
  ['Tools', 'Measurement'],
  ['Superposition'],
  ['Clipping'],
  ['Move', 'Tools'],
  ['QueryLanguages'],
  ['Snapshots'],
];

const zipped = promisify(gzip);
const kB = (n) => `${Math.round(n / 1000)} kB`;
const MB = (n) => `${(n / 1e6).toFixed(1)} MB`;

async function size({ file, code }) {
  const r = await build({
    ...(file
      ? { entryPoints: [join(root, file)] }
      : { stdin: { contents: code, resolveDir: join(root, 'examples/struct-own-build/src'), sourcefile: 'entry.ts' } }),
    bundle: true,
    minify: true,
    format: 'esm',
    platform: 'browser',
    conditions: ['molstar-src'],
    define: { 'process.env.NODE_ENV': '"production"' },
    loader: { '.png': 'file', '.jpg': 'file', '.svg': 'file' },
    write: false,
    logLevel: 'error',
    absWorkingDir: root,
    outdir: join(root, 'out'),
  });
  const js = r.outputFiles.find((f) => f.path.endsWith('.js')).contents;
  return { min: js.length, gzip: (await zipped(js, { level: 9 })).length };
}

const row = (name, ...cells) => console.log(`${name.padEnd(44)}${cells.map((c) => c.padEnd(12)).join('')}`);
if (process.argv.includes('--features')) {
  const base = await size({ code: viewer(Base) });
  row('added to a viewer', 'minified', 'gzip');
  const add = async (name, code) => {
    const s = await size({ code });
    row(name, `+${kB(s.min - base.min)}`, `+${kB(s.gzip - base.gzip)}`);
  };
  for (const names of Added) await add(names.join(', '), viewer([...Base, ...names]));
  for (const part of ['rings', 'pairs', 'grid', 'rows', 'regions', 'files']) {
    const name = `${part[0].toUpperCase()}${part.slice(1)}Part`;
    const more = `import { ${name} } from '@molstar/struct-plugin/features/sequence/parts/${part}';`;
    await add(`Sequence.with({ parts: [${name}] })`, viewer(Base, `${more} export const part = ${name};`));
  }
} else {
  row('composition', 'one file', 'gzip');
  for (const c of Compositions) {
    const s = await size(c);
    row(c.name, MB(s.min), MB(s.gzip));
  }
}
