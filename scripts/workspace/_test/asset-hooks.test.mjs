/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { spawnSync } from 'node:child_process';
import { mkdtemp, realpath, rm, writeFile } from 'node:fs/promises';
import { tmpdir } from 'node:os';
import path from 'node:path';
import { pathToFileURL } from 'node:url';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { resolveAsset } from '../asset-hooks.mjs';

const hooks = pathToFileURL(path.resolve(import.meta.dirname, '../asset-hooks.mjs')).href;

describe("the checks' asset imports", () => {
  it('resolve relative and file imports of images and styles to their URL', () => {
    const parent = 'file:///repo/packages/x/lib/index.js';
    expect(resolveAsset('./images/cells.jpg', parent)).toBe('file:///repo/packages/x/lib/images/cells.jpg');
    expect(resolveAsset('../style.scss', parent)).toBe('file:///repo/packages/x/style.scss');
    expect(resolveAsset('file:///a/b.png', parent)).toBe('file:///a/b.png');
    for (const specifier of ['./index.js', 'pkg/images/a.jpg', './data.json']) {
      expect(resolveAsset(specifier, parent), specifier).toBeUndefined();
    }
    expect(resolveAsset('./a.jpg', undefined)).toBeUndefined();
  });

  // a library compiled by `tsc -b` alone: its code in `lib/`, its images not copied there
  let dir;
  beforeAll(async () => {
    dir = await realpath(await mkdtemp(path.join(tmpdir(), 'molstar-asset-hooks-')));
    await writeFile(
      path.join(dir, 'index.mjs'),
      "import cells from './images/cells.jpg';\nimport style from './style.css';\nexport default [cells, style];\n",
    );
  });
  afterAll(() => rm(dir, { recursive: true, force: true }));
  const importIn = (register) =>
    spawnSync(
      process.execPath,
      [
        '--input-type=module',
        '-e',
        `${register ? `(await import(${JSON.stringify(hooks)})).registerAssetHooks();` : ''}
        const m = await import(${JSON.stringify(pathToFileURL(path.join(dir, 'index.mjs')).href)});
        console.log(JSON.stringify(m.default));`,
      ],
      { encoding: 'utf8' },
    );

  it('load where the files are not built, each its URL', () => {
    const run = importIn(true);
    expect(run.status, run.stderr).toBe(0);
    const base = pathToFileURL(dir).href;
    expect(JSON.parse(run.stdout)).toEqual([`${base}/images/cells.jpg`, `${base}/style.css`]);
    // without the hooks, Node finds no such module
    const plain = importIn(false);
    expect(plain.status).not.toBe(0);
    expect(plain.stderr).toContain('ERR_MODULE_NOT_FOUND');
  });
});
