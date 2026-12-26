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

// The example on its own page, with no graphics (jsdom): what the reader changes is saved with the entry, and is there
// when it is opened again.

const read = (path: string) => readFileSync(resolve(import.meta.dirname, path));
let made: readonly { dispose(): unknown }[] = [];
beforeEach(() => {
  Element.prototype.scrollIntoView = () => {}; // jsdom has none
  vi.stubGlobal('fetch', async () => new Response(read('../../../../data/examples/1cbs_full.bcif')));
});
const close = async () => {
  for (const m of made) await m.dispose();
  made = [];
  document.head.innerHTML = document.body.innerHTML = '';
};
afterEach(async () => {
  await close();
  localStorage.clear();
});

const open = async () => {
  const html = read('../index.html').toString();
  document.head.innerHTML = /<style>[\s\S]*<\/style>/.exec(html)![0];
  document.body.innerHTML = /<body[^>]*>([\s\S]*)<script/.exec(html)![1];
  const [figure] = await start(`${location.origin}/1cbs_full.bcif`);
  made = [figure];
  // the first rows take over a second on a slow machine (CI), more than `waitFor` waits by default
  await vi.waitFor(() => expect(row('Water')).toBeDefined(), 10_000);
  return figure;
};
const row = (name: string) =>
  [...document.querySelectorAll<HTMLElement>('#contents [role="treeitem"]')].find((r) => r.textContent!.includes(name));
const eye = (name: string) => row(name)!.querySelector<HTMLElement>('[aria-label^="Visibility"]')!;
const hidden = (name: string) => eye(name).getAttribute('aria-pressed') === 'false';

it('a water hidden and a note are saved with the entry, and are there when it is opened again', async () => {
  const { plugin } = await open();
  row('Water')!.click();
  await vi.waitFor(() => expect(document.querySelector('#details')!.textContent).toContain('Water'));
  eye('Water').click();
  await vi.waitFor(() => expect(hidden('Water')).toBe(true));
  await plugin.settle();
  document.querySelector<HTMLTextAreaElement>('#notes')!.value = 'Try R132A';
  document.querySelector<HTMLElement>('#save')!.click();
  await vi.waitFor(() => expect(document.querySelector('#saved')!.textContent).toMatch(/^Saved/));
  await close();

  await open();
  expect(document.querySelector<HTMLTextAreaElement>('#notes')!.value).toBe('Try R132A');
  expect(document.querySelector('#saved')!.textContent).toMatch(/^Saved/);
  expect(hidden('Water')).toBe(true);
});
