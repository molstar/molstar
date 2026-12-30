// @module-tag medium

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { expect, it } from 'vitest';
import { lightName } from '../light.mjs';
import { PageFiles, pageFileServer } from '../page-files.mjs';

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '../../..');

it('makes each file of an exported page from the sources, its licences beside it; nothing for another address', async () => {
  const file = pageFileServer(root);
  const at = '/apps/struct-viewer/build/page';
  for (const [folder, { script }] of Object.entries(PageFiles)) {
    const full = await file(`${at}/${folder}/${script}`);
    const light = await file(`${at}/${folder}/${lightName(script)}`);
    expect(light.length).toBeGreaterThan(1_000_000);
    expect(light.length).toBeLessThan(full.length * 0.9);
    // what it leaves out says where it is; none of WebGPU's shaders
    expect(String(light)).toContain(`without particles: use ${script} in its place`);
    expect(String(full)).toMatch(/@workgroup_size/);
    expect(String(light)).not.toMatch(/@workgroup_size/);
    expect(String(await file(`${at}/${folder}/THIRD-PARTY-LICENSES.txt`))).toMatch(/MIT/);
  }
  for (const other of ['/apps/struct-viewer/build/index.js', `${at}/molstar/other.js`, `${at}/constructor/x.js`])
    expect(await file(other)).toBeUndefined();
}, 60_000);
