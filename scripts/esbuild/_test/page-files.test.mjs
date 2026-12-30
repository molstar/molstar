// @module-tag medium

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { expect, it } from 'vitest';
import { PageFiles, pageFileServer } from '../page-files.mjs';

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '../../..');

it('makes each file of an exported page from the sources, its licences beside it; nothing for another address', async () => {
  const file = pageFileServer(root);
  const at = '/apps/struct-viewer/build/page';
  for (const [folder, { script }] of Object.entries(PageFiles)) {
    expect((await file(`${at}/${folder}/${script}`)).length).toBeGreaterThan(1_000_000);
    expect(String(await file(`${at}/${folder}/THIRD-PARTY-LICENSES.txt`))).toMatch(/MIT/);
  }
  for (const other of ['/apps/struct-viewer/build/index.js', `${at}/molstar/other.js`, `${at}/constructor/x.js`])
    expect(await file(other)).toBeUndefined();
}, 60_000);
