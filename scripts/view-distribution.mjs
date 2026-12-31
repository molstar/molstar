/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import * as esbuild from 'esbuild';
import fs from 'node:fs/promises';
import path from 'node:path';
import { gzipSync } from 'node:zlib';
import { build as vite } from 'vite';
import { lightName, lightOptions } from './esbuild/light.mjs';
import { mapProblems, packagesOf } from './view-map.mjs';
import { viewReference } from './view-reference.mjs';
import { viewTypes } from './view-types.mjs';
import { checkViewTypes } from './view-types-check.mjs';

// `molstar`'s own files, of one source (`distributions/molstar/src`): the ES module, all it starts with in one file and
// the rest in chunks beside it, and one plain script with everything, which finds no second file from a disk or a zip.
// Why one file and late ones: of the forms tried it had the first picture soonest on a slow line (1.6 Mbit/s: 10.4 s;
// 246 files as they split 12.7; one file with everything 13.2), with a sixth less to load than the split one.

const Images = ['.png', '.jpg', '.svg', '.woff2', '.wasm'];
const External = ['crypto', 'fs', 'path', 'stream'];

/** Builds the module `name` of `src/<source>.ts`; the files it starts with, and its names. */
async function module(dir, name, source, version, outDir) {
  const entry = path.join(dir, `src/${source}.ts`);
  const run = async (codeSplitting, write) => {
    const { output } = await vite({
      configFile: false,
      root: dir,
      logLevel: 'error',
      publicDir: false,
      define: { 'process.env.NODE_ENV': '"production"', __MOLSTAR_PLUGIN_VERSION__: JSON.stringify(version) },
      resolve: { conditions: ['molstar-src', 'module', 'browser', 'import', 'default'] },
      build: {
        write,
        outDir,
        emptyOutDir: false,
        target: 'es2022',
        minify: true,
        modulePreload: false,
        assetsInlineLimit: () => true,
        rolldownOptions: {
          input: { [name]: entry },
          external: External,
          preserveEntrySignatures: 'strict',
          output: {
            format: 'es',
            entryFileNames: '[name].js',
            chunkFileNames: 'chunks/[name]-[hash].js',
            ...(codeSplitting ? { codeSplitting } : {}),
          },
        },
      },
    });
    return new Map(output.filter((o) => o.type === 'chunk').map((c) => [c.fileName, c]));
  };
  const startOf = (chunks, from = [`${name}.js`]) => {
    const files = new Set();
    const add = (file) => {
      if (files.has(file) || !chunks.has(file)) return;
      files.add(file);
      chunks.get(file).imports.forEach(add);
    };
    from.forEach(add);
    return [...files];
  };
  // what it starts with, asked of a build that splits it as it falls
  const split = await run(undefined, false);
  const start = new Set(startOf(split).flatMap((file) => split.get(file).moduleIds));
  const chunks = await run({ groups: [{ name: 'start', test: (id) => start.has(id), minSize: 0 }] }, true);
  refuseCycles(chunks);
  return {
    files: startOf(chunks),
    names: chunks.get(`${name}.js`).exports,
    chunks,
    /** The files with these modules in them, and what each imports, the module's own first. */
    filesOf: (ids) => {
      const of = (id) =>
        [...chunks.values()].find((c) => c.facadeModuleId === id) ??
        [...chunks.values()].find((c) => c.moduleIds.includes(id));
      return {
        files: startOf(chunks, [`${name}.js`, ...ids.flatMap((id) => of(id)?.fileName ?? [])]),
        gone: ids.filter((id) => !of(id)),
      };
    },
  };
}

/** The late modules that a first picture loads, from the root: recorded in a browser by `first-picture.mjs`. */
export const FirstPicture = 'distributions/molstar/first-picture.json';

/** Each graphics backend by its module: a browser draws with one, so a page names the files of that one alone. */
export const Backends = {
  webgpu: 'packages/struct/plugin/src/features/canvas/backends/webgpu.ts',
  webgl: 'packages/struct/plugin/src/features/canvas/backends/webgl.ts',
};

/**
 * What no first picture needs: one import of it from a module that every scene loads (`@molstar/struct-plugin/default`,
 * which has it all) brings hundreds of kB.
 */
const NotFirst = {
  'every feature': /\/struct\/plugin\/src\/default\.ts$/,
  'a graphics backend': /\/graphics\/src\/gl\/(?:webgpu|webgl)\/(?:backend|context)\.ts$/,
  'particles (but their list)':
    /\/(?:graphics\/src\/repr\/particles\/representation|model\/src\/formats\/particles|engine\/core\/src\/state\/(?:transforms|formats)\/particles)\b/,
};

/** The files `files` of `chunks` that have in them what no first picture needs, in words. */
export function notFirst(chunks, files) {
  return files.flatMap((file) =>
    chunks
      .get(file)
      .moduleIds.map((id) => id.split(path.sep).join('/'))
      .flatMap((id) =>
        Object.entries(NotFirst)
          .filter(([, of]) => of.test(id))
          .map(([what]) => `${what}: ${id.replace(/^.*\/(?=packages\/)/, '')} in ${file}`),
      ),
  );
}

/** Two chunks that import each other can run in the wrong order ("S is not a constructor"), in a browser only. */
function refuseCycles(chunks) {
  const done = new Set();
  const visit = (file, path) => {
    if (path.includes(file)) throw new Error(`molstar: chunks in a cycle: ${[...path, file].join(' → ')}`);
    if (done.has(file) || !chunks.has(file)) return;
    for (const next of chunks.get(file).imports) visit(next, [...path, file]);
    done.add(file);
  };
  for (const file of chunks.keys()) visit(file, []);
}

async function script(root, entry, version, outfile, options = {}) {
  return esbuild.build({
    absWorkingDir: root,
    entryPoints: [entry],
    outfile,
    bundle: true,
    format: 'iife',
    platform: 'browser',
    target: ['es2022'],
    conditions: ['molstar-src', 'import', 'default'],
    tsconfig: path.join(root, 'tsconfig.base.json'),
    minify: true,
    external: External,
    loader: Object.fromEntries(Images.map((x) => [x, 'dataurl'])),
    define: { 'process.env.NODE_ENV': '"production"', __MOLSTAR_PLUGIN_VERSION__: JSON.stringify(version) },
    logLevel: 'error',
    ...options,
  });
}

/** The first lines of a file: where its types and its README are. */
const headOf = (version, types) => `// @ts-self-types="./${types}"
// Mol* ${version}. What is in here, to read whole: ./${types} beside this file.
// How to use it: https://cdn.jsdelivr.net/npm/molstar@${version}/README.md
`;

/** The licences of the npm packages that `inputs` are of (minifying takes them out of the files). */
async function licencesOf(root, inputs) {
  const folders = new Set(
    inputs.flatMap((file) => /^(.*node_modules\/(?:@[^/]+\/)?[^/]+)\//.exec(path.resolve(root, file))?.[1] ?? []),
  );
  const parts = [];
  for (const folder of folders) {
    const { name, version, license } = JSON.parse(await fs.readFile(path.join(folder, 'package.json'), 'utf8'));
    const file = (await fs.readdir(folder)).find((f) => /^(?:licen[sc]e|copying)/i.test(f));
    const text = file ? (await fs.readFile(path.join(folder, file), 'utf8')).trim() : '';
    parts.push(`${name} ${version} (${license})\n\n${text}\n`);
  }
  return parts.sort().join(`\n${'-'.repeat(80)}\n\n`);
}

/** The files alone, with no types, reference or check: what a page loads. */
export async function buildViewFiles({ root, outDir }) {
  const dir = path.join(root, 'distributions/molstar');
  const { version } = JSON.parse(await fs.readFile(path.join(root, 'version.json'), 'utf8'));
  await fs.rm(outDir, { recursive: true, force: true });
  const full = 'molstar-view.global.js';
  const [start, seq, { metafile }] = await Promise.all([
    module(dir, 'molstar-view', 'index', version, outDir),
    module(dir, 'molstar-seq', 'seq', version, outDir),
    script(root, path.join(dir, 'src/global.ts'), version, path.join(outDir, full), { metafile: true }),
    script(
      root,
      path.join(dir, 'src/global.ts'),
      version,
      path.join(outDir, lightName(full)),
      lightOptions(root, full),
    ),
  ]);
  await fs.writeFile(
    path.join(outDir, 'THIRD-PARTY-LICENSES.txt'),
    await licencesOf(root, Object.keys(metafile.inputs)),
  );
  // what a page's first picture loads, for a page to name: found in waves else, each a way to the server and back
  const late = JSON.parse(await fs.readFile(path.join(root, FirstPicture), 'utf8'));
  const { files: first, gone } = start.filesOf(late.map((id) => path.join(root, id)));
  if (gone.length)
    throw new Error(
      `${FirstPicture} names what is no module of molstar-view.js any more: ${gone.map((id) => path.relative(root, id)).join(', ')}. Record it again: node scripts/first-picture.mjs`,
    );
  const wrong = notFirst(start.chunks, first);
  if (wrong.length)
    throw new Error(`A first picture would load what it does not use; find who imports it:\n- ${wrong.join('\n- ')}`);
  await fs.writeFile(path.join(outDir, 'first-picture.json'), `${JSON.stringify(first, null, 1)}\n`);
  // (what it loads besides, by the backend that the browser has)
  const backends = Object.fromEntries(
    Object.entries(Backends).map(([id, module]) => {
      const { files, gone } = start.filesOf([path.join(root, module)]);
      if (gone.length) throw new Error(`${module} is no module of molstar-view.js any more (\`Backends\`)`);
      return [id, files.filter((f) => !first.includes(f))];
    }),
  );
  await fs.writeFile(path.join(outDir, 'first-picture-backends.json'), `${JSON.stringify(backends, null, 1)}\n`);
  // (written after minifying, which takes every comment out)
  for (const [file, types] of [
    ['molstar-view.js', 'molstar-view.d.ts'],
    ['molstar-seq.js', 'molstar-seq.d.ts'],
    [full, 'molstar-view.d.ts'],
    [lightName(full), 'molstar-view.d.ts'],
  ]) {
    const at = path.join(outDir, file);
    await fs.writeFile(at, headOf(version, types) + (await fs.readFile(at, 'utf8')));
  }
  return { dir, version, start, seq, first, backends };
}

/** Builds both into `outDir`; the gzipped size of what each starts with, checked against `budgets` (kB). */
export async function buildView({ root, outDir }) {
  const { dir, version, start, seq, first, backends } = await buildViewFiles({ root, outDir });
  const types = await viewTypes({ root, version });
  const view = types.get('molstar-view.d.ts');
  const reference = await viewReference({ root, version, types: view.text });
  await fs.writeFile(path.join(outDir, 'molstar-view.md'), reference.text);
  const problems = mapProblems({
    readme: await fs.readFile(path.join(dir, 'README.md'), 'utf8'),
    exports: view.values,
    types: [...types.values()].map((t) => t.text).join('\n'),
    commands: reference.commands,
    ...packagesOf(root),
  });
  if (problems.length) throw new Error(`The map in distributions/molstar/README.md:\n- ${problems.join('\n- ')}`);
  for (const [file, { text }] of types) await fs.writeFile(path.join(outDir, file), text);
  await checkViewTypes({
    root,
    viewDir: outDir,
    types,
    reference: reference.text,
    names: { 'molstar-view.d.ts': start.names, 'molstar-seq.d.ts': seq.names },
  });
  const sizeOf = async (files) => {
    let size = 0;
    for (const f of files) size += gzipSync(await fs.readFile(path.join(outDir, f)), { level: 9 }).length;
    return Math.round(size / 1000);
  };
  const sizes = {
    'molstar-view.js': await sizeOf(start.files),
    'first picture': await sizeOf([...first, ...backends.webgpu]),
    'molstar-seq.js': await sizeOf(seq.files),
    'molstar-view.global.js': await sizeOf(['molstar-view.global.js']),
    'molstar-view.light.global.js': await sizeOf(['molstar-view.light.global.js']),
  };
  const budgets = JSON.parse(await fs.readFile(path.join(dir, 'budgets.json'), 'utf8'));
  const over = Object.keys(sizes).filter((f) => sizes[f] > budgets[f]);
  console.log(
    `molstar: ${Object.entries(sizes)
      .map(([f, s]) => `${f} ${s} kB`)
      .join(', ')} gzipped (start in ${start.files.length} files)`,
  );
  if (over.length)
    throw new Error(`Over its budget (distributions/molstar/budgets.json, kB gzipped): ${over.join(', ')}`);
  return { sizes, start: start.files };
}

export { script as buildViewScript };
