/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A fixture app built by `app.mjs` (a fixture workspace by `--root`): a module worker whose library is a lazy chunk of
// its own, a classic worker beside it, a dependency's `.wasm` copied, and the third-party licences listed. And one whose
// start is merged.

import { spawnSync } from 'node:child_process';
import { mkdir, mkdtemp, readdir, readFile, realpath, rm, writeFile } from 'node:fs/promises';
import { tmpdir } from 'node:os';
import path from 'node:path';
import { pathToFileURL } from 'node:url';
import { Worker } from 'node:worker_threads';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { startFiles } from '../start-closure.mjs';

const script = path.resolve(import.meta.dirname, '../app.mjs');
// (module (func (export "add") (param i32 i32) (result i32) local.get 0 local.get 1 i32.add))
const AddWasm = Uint8Array.from([
  0, 97, 115, 109, 1, 0, 0, 0, 1, 7, 1, 96, 2, 127, 127, 1, 127, 3, 2, 1, 0, 7, 7, 1, 3, 97, 100, 100, 0, 0, 10, 9, 1,
  7, 0, 32, 0, 32, 1, 106, 11,
]);

let root;
const files = async (base, entries) => {
  for (const [name, content] of Object.entries(entries)) {
    const file = path.join(base, name);
    await mkdir(path.dirname(file), { recursive: true });
    await writeFile(
      file,
      typeof content === 'string' ? content : content instanceof Uint8Array ? content : JSON.stringify(content),
    );
  }
};
beforeAll(async () => {
  root = await realpath(await mkdtemp(path.join(tmpdir(), 'molstar-app-build-')));
  await files(root, {
    'version.json': { version: '0.0.0-fixture' },
    'scripts/workspace/inventory.json': {
      packages: [
        { name: 'fixture-app', path: 'apps/fixture', kind: 'app' },
        { name: 'merged-app', path: 'apps/merged', kind: 'app' },
        { name: '@fixture/late', path: 'packages/late', kind: 'library' },
      ],
    },
    'apps/fixture/package.json': {
      name: 'fixture-app',
      dependencies: { 'fixture-lib': '1.0.0', 'fixture-wasm': '1.0.0' },
      molstar: {
        format: 'esm',
        filename: 'index.js',
        workers: { 'worker.js': { entry: 'src/worker.ts', type: 'module' }, 'classic.js': 'src/classic.ts' },
        copy: { 'add.wasm': 'fixture-wasm/add.wasm' },
      },
    },
    'apps/merged/package.json': {
      name: 'merged-app',
      molstar: { format: 'esm', filename: 'index.js', mergeStart: true },
    },
    'apps/merged/tsconfig.json': { compilerOptions: { target: 'es2022' } },
    // `a` for both lazy parts, `b` for one, `c` for the start alone: three chunks where they are not merged; `a` and `b`
    // import each other
    'apps/merged/src/index.ts': `import { b } from './b.js';
import { c } from './c.js';
const said: string[] = (globalThis as any).said;
said.push('index', b(), c());
export const both = async () => [(await import('./one.js')).one, (await import('./two.js')).default, (await import('./old.cjs')).default.old];
`,
    'apps/merged/src/a.ts':
      "import { b } from './b.js';\n(globalThis as any).said.push('a');\nexport const a = { n: 1 };\nexport const viaB = () => b();\n",
    'apps/merged/src/b.ts':
      "import { a } from './a.js';\n(globalThis as any).said.push('b');\nexport const b = () => `b${a.n}`;\n",
    'apps/merged/src/c.ts': "(globalThis as any).said.push('c');\nexport const c = () => 'c1';\n",
    'apps/merged/src/one.ts': "import { a } from './a.js';\nexport const one = ++a.n;\n",
    'apps/merged/src/two.ts':
      "import { a } from './a.js';\nimport { b } from './b.js';\nexport default `${a.n} ${b()}`;\n",
    'apps/merged/src/old.cjs': "module.exports = { old: 'cjs' };\n",
    // a library with a small entry of a CDN's, whose one late module is what is merged
    'packages/late/package.json': {
      name: '@fixture/late',
      molstar: {
        entry: 'src/index.ts',
        format: 'esm',
        filename: 'late.js',
        mergeStart: 'src/draw.ts',
        bareAddress: 'any-address.js',
        single: { entry: 'src/index.ts', filename: 'late.global.js', format: 'iife' },
      },
    },
    'packages/late/tsconfig.json': { compilerOptions: { target: 'es2022' } },
    'packages/late/src/index.ts': "export const draw = async () => (await import('./draw.js')).draw();\n",
    'packages/late/src/draw.ts':
      "import { a } from './a.js';\nexport const draw = async () => [a.n, (await import('./more.js')).more];\n",
    'packages/late/src/a.ts': 'export const a = { n: 1 };\n',
    'packages/late/src/more.ts': "import { a } from './a.js';\nexport const more = ++a.n;\n",
    'apps/fixture/tsconfig.json': { compilerOptions: { target: 'es2022' } },
    'apps/fixture/src/shared.ts': 'export const twice = (x: number) => 2 * x;\n',
    'apps/fixture/src/index.ts':
      "import { twice } from './shared.js';\nexport const start = () => new Worker('worker.js', { type: 'module' });\nconsole.log(twice(1));\n",
    'apps/fixture/src/worker.ts': `import { twice } from './shared.js';
const scope = self as unknown as { addEventListener(t: string, f: (e: { data: number }) => void): void; postMessage(v: number): void };
scope.addEventListener('message', async (e) => {
  const { addOne } = await import('fixture-lib');
  scope.postMessage(addOne(twice(e.data)));
});
`,
    'apps/fixture/src/classic.ts':
      "self.addEventListener('message', async () => { const { addOne } = await import('fixture-lib'); self.postMessage(addOne(1)); });\n",
    'apps/fixture/node_modules/fixture-lib/package.json': {
      name: 'fixture-lib',
      version: '1.0.0',
      license: 'MIT',
      type: 'module',
      main: 'index.js',
    },
    'apps/fixture/node_modules/fixture-lib/index.js':
      "globalThis.fixtureLibrary = 'the-lazy-library';\nexport const addOne = (x) => x + 1;\n",
    'apps/fixture/node_modules/fixture-lib/LICENSE': 'The fixture library licence.',
    'apps/fixture/node_modules/fixture-wasm/package.json': {
      name: 'fixture-wasm',
      version: '1.0.0',
      license: 'Apache-2.0',
    },
    'apps/fixture/node_modules/fixture-wasm/LICENSE': 'The fixture binary licence.',
    'apps/fixture/node_modules/fixture-wasm/add.wasm': AddWasm,
  });
});
afterAll(() => rm(root, { recursive: true, force: true }));

describe("an app's worker and a dependency's binary, built beside its entries", { tags: ['medium'] }, () => {
  it('the worker at its name, its library a chunk it alone fetches, the binary copied, the licences listed', async () => {
    const run = spawnSync(process.execPath, [script, 'apps/fixture', '--prd', '--root', root], { encoding: 'utf8' });
    expect(run.status, run.stderr).toBe(0);
    const out = path.join(root, 'apps/fixture/build');
    const chunks = await readdir(path.join(out, 'chunks'));
    expect((await readdir(out)).sort()).toEqual(
      ['THIRD-PARTY-LICENSES.txt', 'add.wasm', 'chunks', 'classic.js', 'index.js', 'worker.js'].sort(),
    );

    // the library: one chunk, imported by the worker alone (not by the page, nor by the code both share)
    const chunkText = Object.fromEntries(
      await Promise.all(chunks.map(async (c) => [c, await readFile(path.join(out, 'chunks', c), 'utf8')])),
    );
    const library = chunks.filter((c) => chunkText[c].includes('the-lazy-library'));
    expect(library).toHaveLength(1);
    const page = await readFile(path.join(out, 'index.js'), 'utf8');
    const worker = await readFile(path.join(out, 'worker.js'), 'utf8');
    expect(page).not.toContain(library[0]);
    expect(worker).toContain(library[0]);
    for (const c of chunks) if (c !== library[0]) expect(chunkText[c]).not.toContain(library[0]);
    // the classic worker: one script, the library inlined
    const classic = await readFile(path.join(out, 'classic.js'), 'utf8');
    expect(classic).toContain('the-lazy-library');
    expect(classic).not.toMatch(/\bimport\(/);

    // the module worker runs, its lazy chunk fetched by its own URL
    await writeFile(path.join(out, 'package.json'), '{ "type": "module" }');
    const shim = `const { parentPort } = require('node:worker_threads');
      globalThis.self = parentPort;
      import(${JSON.stringify(pathToFileURL(path.join(out, 'worker.js')).href)});`;
    const w = new Worker(shim, { eval: true });
    try {
      const reply = new Promise((resolve, reject) => {
        w.once('message', resolve);
        w.once('error', reject);
      });
      w.postMessage(5);
      expect(await reply).toBe(11);
    } finally {
      await w.terminate();
    }

    // the binary: the package's bytes, a module that adds
    const wasm = await readFile(path.join(out, 'add.wasm'));
    expect(new Uint8Array(wasm)).toEqual(AddWasm);
    const { instance } = await WebAssembly.instantiate(wasm);
    expect(instance.exports.add(2, 3)).toBe(5);

    // the licences: the bundled library and the copied binary's package, with their texts; the app's own code not
    const licences = await readFile(path.join(out, 'THIRD-PARTY-LICENSES.txt'), 'utf8');
    expect(licences).toContain("Third-party software in fixture-app's build: 2 packages.");
    expect(licences).toContain(
      'fixture-lib 1.0.0\nLicence: MIT\nShipped: bundled\n\n--- LICENSE ---\nThe fixture library licence.',
    );
    expect(licences).toContain(
      'fixture-wasm 1.0.0\nLicence: Apache-2.0\nShipped: copied as add.wasm\n\n--- LICENSE ---\nThe fixture binary licence.',
    );
  });
});

describe('an app whose start is merged (viewer › The app › The start)', { tags: ['medium'] }, () => {
  it('its static code is one chunk beside the entry, evaluated in order, shared with its lazy parts', async () => {
    const args = [script, 'apps/merged', '--prd', '--metafile', '--root', root];
    const run = spawnSync(process.execPath, args, { encoding: 'utf8' });
    expect(run.status, run.stderr).toBe(0);
    const out = path.join(root, 'apps/merged/build');
    const meta = JSON.parse(await readFile(path.join(out, 'index.meta.json'), 'utf8'));
    const start = startFiles(meta, 'apps/merged/build/index.js');
    const withSources = start.filter((f) => Object.keys(meta.outputs[f].inputs).some((i) => i.startsWith('apps/')));
    expect(withSources).toHaveLength(1);
    expect(Object.keys(meta.outputs[withSources[0]].inputs).sort()).toEqual(
      ['a', 'b', 'c', 'index'].map((n) => `apps/merged/src/${n}.ts`),
    );

    await writeFile(path.join(out, 'package.json'), '{ "type": "module" }');
    globalThis.said = [];
    try {
      const { both } = await import(/* @vite-ignore */ pathToFileURL(path.join(out, 'index.js')).href);
      expect(globalThis.said).toEqual(['a', 'b', 'c', 'index', 'b1', 'c1']);
      // one instance of `a`, the start's: what a lazy part changes, all see
      expect(await both()).toEqual([2, '2 b2', 'cjs']);
      expect(globalThis.said).toHaveLength(6);
    } finally {
      delete globalThis.said;
    }
  });

  const merged = (...more) =>
    spawnSync(process.execPath, [script, 'apps/merged', '--prd', '--root', root, ...more], { encoding: 'utf8' });
  const source = (name) => path.join(root, 'apps/merged', name);
  const built = async () => (await readdir(source('build/chunks'))).sort();
  /** Runs `then` with the fixture's files as `changed`, and puts them back. */
  const withFiles = async (changed, then) => {
    const was = {};
    for (const name of Object.keys(changed)) was[name] = await readFile(source(name), 'utf8').catch(() => undefined);
    await files(source('.'), changed);
    try {
      return await then();
    } finally {
      for (const [name, text] of Object.entries(was))
        await (text === undefined ? rm(source(name)) : writeFile(source(name), text));
    }
  };

  it('a change of the start renames the start alone, one of a lazy part it and the start', async () => {
    expect(merged().status).toBe(0);
    const before = await built();
    const gone = async () => {
      expect(merged().status).toBe(0);
      const after = await built();
      expect(after).toHaveLength(before.length);
      return before.filter((f) => !after.includes(f)).map((f) => f.replace(/-[^-]+$/, ''));
    };
    const c = "(globalThis as any).said.push('c');\nexport const c = () => 'c2';\n";
    expect(await withFiles({ 'src/c.ts': c }, gone)).toEqual(['chunk']);
    const two = "import { a } from './a.js';\nimport { b } from './b.js';\nexport default `${b()} ${a.n}`;\n";
    expect((await withFiles({ 'src/two.ts': two }, gone)).sort()).toEqual(['chunk', 'two']);
  });

  it('refuses a start that awaits at its top level: a lazy part it awaits would wait for it', async () => {
    const c = "export const c = () => 'c1';\nexport const late = await import('./one.js');\n";
    const run = await withFiles({ 'src/c.ts': c }, () => merged());
    expect(run.status).not.toBe(0);
    expect(run.stderr).toContain('a module of the start has a top-level await');
  });

  it("refuses a module worker that shares a lazy module with the page: the page's start would run in it", async () => {
    const manifest = JSON.parse(await readFile(source('package.json'), 'utf8'));
    manifest.molstar.workers = { 'worker.js': { entry: 'src/worker.ts', type: 'module' } };
    const run = await withFiles(
      { 'package.json': JSON.stringify(manifest), 'src/worker.ts': "self.onmessage = () => import('./one.js');\n" },
      () => merged(),
    );
    expect(run.status).not.toBe(0);
    expect(run.stderr).toContain('build/worker.js shares a lazy module with the page');
  });
});

describe('a small entry that loads the rest late (`@molstar/mvs-stories`, The element)', { tags: ['medium'] }, () => {
  it('its start is itself, the late module one chunk; the bare address imports it by its whole path', async () => {
    const args = [script, 'packages/late', '--prd', '--metafile', '--root', root];
    const run = spawnSync(process.execPath, args, { encoding: 'utf8' });
    expect(run.status, run.stderr).toBe(0);
    const out = path.join(root, 'packages/late/build');
    const { outputs } = JSON.parse(await readFile(path.join(out, 'late.meta.json'), 'utf8'));
    expect(startFiles({ outputs }, 'packages/late/build/late.js')).toEqual(['packages/late/build/late.js']);
    const sources = Object.values(outputs).map((o) => Object.keys(o.inputs).sort());
    expect(sources).toContainEqual(['packages/late/src/a.ts', 'packages/late/src/draw.ts']);
    expect(await readFile(path.join(out, 'any-address.js'), 'utf8')).toBe(
      "import 'https://cdn.jsdelivr.net/npm/@fixture/late@0.0.0-fixture/build/late.js';\n",
    );
    await writeFile(path.join(out, 'package.json'), '{ "type": "module" }');
    const { draw } = await import(/* @vite-ignore */ pathToFileURL(path.join(out, 'late.js')).href);
    expect(await draw()).toEqual([1, 2]);
    // `single` as a plain script: all in one, no module and no chunk to find
    const plain = await readFile(path.join(out, 'late.global.js'), 'utf8');
    expect(plain).toContain('=>{');
    expect(plain).not.toMatch(/\bimport\s*\(|^\s*(?:import|export)\b/m);
  });
});
