/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { mkdir, mkdtemp, realpath, rm, writeFile } from 'node:fs/promises';
import { tmpdir } from 'node:os';
import path from 'node:path';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { resolveCopy, splitPackagePath } from '../copy.mjs';
import { collectLicences, formatLicences, packageDirOfInput } from '../licences.mjs';
import { getOutputFile } from '../outputs.mjs';
import { getModuleWorkerEntry, getWorkerSpecs } from '../workers.mjs';

describe("an app's workers", () => {
  it('are classic scripts by a string, module workers of an esm app by { entry, type }', () => {
    const workers = { 'a.js': 'src/a.ts', 'w/b.js': { entry: 'src/b.ts', type: 'module' }, 'c.js': { entry: 'c.ts' } };
    expect(getWorkerSpecs(workers, { esm: true })).toEqual([
      { name: 'a.js', entry: 'src/a.ts', module: false },
      { name: 'w/b.js', entry: 'src/b.ts', module: true },
      { name: 'c.js', entry: 'c.ts', module: false },
    ]);
    expect(getWorkerSpecs(undefined, { esm: false })).toEqual([]);
    expect(() => getWorkerSpecs(workers, { esm: false })).toThrow(/esm/);
    expect(() => getWorkerSpecs({ 'a.js': { entry: 'a.ts', type: 'shared' } }, { esm: true })).toThrow();
    expect(() => getWorkerSpecs({ 'a.js': { type: 'module' } }, { esm: true })).toThrow();
  });

  it("a module worker is an entry of the app's split build at its name", () => {
    const out = path.resolve('/app/build');
    expect(getModuleWorkerEntry(out, '/app/src/w.ts', path.join(out, 'workers/meso.js'))).toEqual({
      in: '/app/src/w.ts',
      out: 'workers/meso',
    });
  });

  it("outputs are the app's own files, never chunks/ nor one taken", () => {
    const out = path.resolve('/app/build');
    expect(getOutputFile(out, 'rapier.wasm', ['index.js'], 'the copy')).toBe(path.join(out, 'rapier.wasm'));
    for (const name of ['index.js', '../x.wasm', 'chunks/x.wasm', '']) {
      expect(() => getOutputFile(out, name, ['index.js'], 'the copy'), name).toThrow();
    }
  });
});

// a fixture's installed packages: one bundled (MIT, a licence file), one copied (Apache-2.0, a licence and a notice),
// one with no licence file
let root;
beforeAll(async () => {
  root = await realpath(await mkdtemp(path.join(tmpdir(), 'molstar-app-assets-')));
  const pkg = async (dir, manifest, files = {}) => {
    await mkdir(dir, { recursive: true });
    await writeFile(path.join(dir, 'package.json'), JSON.stringify(manifest));
    for (const [name, text] of Object.entries(files)) await writeFile(path.join(dir, name), text);
  };
  await pkg(path.join(root, 'apps/a'), { name: 'a', dependencies: { '@x/wasm': '1.0.0' } });
  await pkg(
    path.join(root, 'node_modules/.pnpm/lib@2.1.0/node_modules/lib'),
    { name: 'lib', version: '2.1.0', license: 'MIT' },
    { LICENSE: 'MIT text', 'index.js': '' },
  );
  await pkg(
    path.join(root, 'node_modules/@x/wasm'),
    { name: '@x/wasm', version: '1.0.0', license: { type: 'Apache-2.0' } },
    { 'LICENSE.txt': 'Apache text', NOTICE: 'notice text', 'x_bg.wasm': 'bytes' },
  );
  await pkg(path.join(root, 'node_modules/bare'), { name: 'bare', version: '0.1.0' }, { 'index.js': '' });
});
afterAll(() => rm(root, { recursive: true, force: true }));

describe("a dependency's file copied", () => {
  it('names its package and path', () => {
    expect(splitPackagePath('@x/wasm/pkg/x_bg.wasm')).toEqual({ name: '@x/wasm', subpath: 'pkg/x_bg.wasm' });
    expect(splitPackagePath('lib/a.wasm')).toEqual({ name: 'lib', subpath: 'a.wasm' });
  });

  it("is resolved from the app's own dependencies", () => {
    const app = path.join(root, 'apps/a');
    const manifest = { dependencies: { '@x/wasm': '1.0.0', missing: '1.0.0' } };
    expect(resolveCopy(app, manifest, 'x.wasm', '@x/wasm/x_bg.wasm')).toEqual({
      from: path.join(root, 'node_modules/@x/wasm/x_bg.wasm'),
      packageDir: path.join(root, 'node_modules/@x/wasm'),
    });
    expect(() => resolveCopy(app, manifest, 'x.wasm', 'bare/index.js')).toThrow(/dependencies/);
    expect(() => resolveCopy(app, manifest, 'x.wasm', 'missing/a.wasm')).toThrow(/not installed/);
    expect(() => resolveCopy(app, manifest, 'x.wasm', '@x/wasm/none.wasm')).toThrow(/not a file/);
    expect(() => resolveCopy(app, manifest, 'x.wasm', '@x/wasm/../../a')).toThrow();
    expect(() => resolveCopy(app, manifest, 'x.wasm', '@x/wasm')).toThrow();
  });
});

describe('the licences of a build', () => {
  it('are the packages after the last node_modules/ of its inputs', () => {
    expect(packageDirOfInput(root, 'node_modules/.pnpm/lib@2.1.0/node_modules/lib/index.js')).toBe(
      path.join(root, 'node_modules/.pnpm/lib@2.1.0/node_modules/lib'),
    );
    expect(packageDirOfInput(root, 'node_modules/@x/wasm/a/b.js')).toBe(path.join(root, 'node_modules/@x/wasm'));
    for (const input of [
      'packages/core/src/a.ts',
      'sass-plugin-0:packages/ui/core/a.scss',
      'node_modules/.pnpm/x',
      '(disabled):node_modules/.pnpm/ws@8.0.0/node_modules/ws/browser.js',
    ]) {
      expect(packageDirOfInput(root, input), input).toBeUndefined();
    }
  });

  it('list each package once: its version, licence, how it ships and its licence files', () => {
    const inputs = [
      'node_modules/.pnpm/lib@2.1.0/node_modules/lib/index.js',
      'node_modules/.pnpm/lib@2.1.0/node_modules/lib/index.js',
      'node_modules/bare/index.js',
      'apps/a/src/index.ts',
    ];
    const licences = collectLicences(root, inputs, [
      { name: 'x.wasm', packageDir: path.join(root, 'node_modules/@x/wasm') },
    ]);
    expect(licences).toEqual([
      {
        name: '@x/wasm',
        version: '1.0.0',
        licence: 'Apache-2.0',
        bundled: false,
        copied: ['x.wasm'],
        texts: [
          { file: 'LICENSE.txt', text: 'Apache text' },
          { file: 'NOTICE', text: 'notice text' },
        ],
      },
      { name: 'bare', version: '0.1.0', licence: 'not stated', bundled: true, copied: [], texts: [] },
      {
        name: 'lib',
        version: '2.1.0',
        licence: 'MIT',
        bundled: true,
        copied: [],
        texts: [{ file: 'LICENSE', text: 'MIT text' }],
      },
    ]);
    const text = formatLicences('a', licences);
    expect(text).toContain("Third-party software in a's build: 3 packages.");
    expect(text).toContain(
      '@x/wasm 1.0.0\nLicence: Apache-2.0\nShipped: copied as x.wasm\n\n--- LICENSE.txt ---\nApache text',
    );
    expect(text).toContain('bare 0.1.0\nLicence: not stated\nShipped: bundled\n\n(no licence file in the package)');
  });
});
