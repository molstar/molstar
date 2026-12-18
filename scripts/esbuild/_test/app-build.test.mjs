/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A fixture app built by `app.mjs` (a fixture workspace by `--root`): a module worker whose library is a lazy chunk of
// its own, a classic worker beside it, a dependency's `.wasm` copied, and the third-party licences listed.

import { spawnSync } from 'node:child_process';
import { mkdir, mkdtemp, readdir, readFile, realpath, rm, writeFile } from 'node:fs/promises';
import { tmpdir } from 'node:os';
import path from 'node:path';
import { pathToFileURL } from 'node:url';
import { Worker } from 'node:worker_threads';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';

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
    'scripts/workspace/inventory.json': { packages: [{ name: 'fixture-app', path: 'apps/fixture', kind: 'app' }] },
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
