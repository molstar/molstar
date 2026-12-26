// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterEach, beforeEach, expect, it, vi } from 'vitest';
import { start } from '../start.js';

// The example on its own page, with no graphics (jsdom): each canvas loads its file and leaves its element as it was.

const read = (path: string) => readFileSync(resolve(import.meta.dirname, path));
const File = `${location.origin}/1cbs_full.bcif`;
let made: readonly { dispose(): unknown }[] = [];
beforeEach(() => {
  document.body.innerHTML = /<body[^>]*>([\s\S]*)<script/.exec(read('../index.html').toString())![1];
  vi.stubGlobal('fetch', async () => new Response(read('../../../../data/examples/1cbs_full.bcif')));
});
afterEach(async () => {
  for (const m of made) await m.dispose();
  document.body.innerHTML = '';
});

it('loads the structure in each of its four canvases', async () => {
  const canvases = await start(File);
  made = canvases;
  for (const c of canvases) {
    expect(await c.loaded).toMatchObject([{ ok: true }]);
    expect(c.plugin.models.scene.roots.value.map((r) => r.label)).toEqual(['1CBS']);
  }
  for (const c of canvases) await c.dispose();
  expect([...document.querySelectorAll('.view')].map((v) => v.childElementCount)).toEqual([0, 0, 0, 0]);
});
