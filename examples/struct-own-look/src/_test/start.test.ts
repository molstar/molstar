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

// The example on its own page, with no graphics (jsdom): the selectors of its CSS find the viewer, the theme follows the page.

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

it('puts the theme its CSS names on the viewer, and turns it with the page', async () => {
  const [host] = await start(File);
  made = [host];
  expect(await host.loaded).toMatchObject([{ ok: true }]);
  expect(host.shown.value).toBe('club.tab.reading');
  // the example's own selectors (without the comment)
  const css = read('../look.css').toString();
  const [root, light, dark] = [...css.matchAll(/^(#viewer [^{]+?) \{/gm)].map((m) => m[1]);
  const viewer = document.querySelector(root);
  expect(viewer).not.toBeNull();
  expect(document.querySelector(light)).toBe(viewer);
  document.querySelector('button')!.click();
  await vi.waitFor(() => expect(document.querySelector(dark)).toBe(viewer));
  expect(document.querySelector<HTMLElement>('.page')!.dataset.page).toBe('dark');
});
