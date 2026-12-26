// @vitest-environment jsdom
// @module-tag medium

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterEach, beforeEach, expect, it, vi } from 'vitest';
import { start } from '../start.js';

// The example on its own page, with no graphics (jsdom).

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

it('loads the structure and leaves the focus and the keys in the page’s field', async () => {
  const field = document.querySelector('input')!;
  field.focus();
  const viewers = await start(File);
  made = viewers;
  const [viewer] = viewers;
  expect(await viewer.loaded).toMatchObject([{ ok: true }]);
  expect(document.activeElement).toBe(field);
  const steps = viewer.plugin.models.history.steps.value.length;
  for (const key of ['h', '?', 'r', 'Escape']) {
    expect(field.dispatchEvent(new KeyboardEvent('keydown', { key, bubbles: true, cancelable: true }))).toBe(true);
  }
  expect(document.activeElement).toBe(field);
  expect(viewer.plugin.models.history.steps.value).toHaveLength(steps);
});
