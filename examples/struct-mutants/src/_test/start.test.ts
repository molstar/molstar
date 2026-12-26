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

// The example on its own page, with no graphics (jsdom): the table follows what is picked, wherever it was.

const read = (path: string) => readFileSync(resolve(import.meta.dirname, path));
let made: readonly { dispose(): unknown }[] = [];
beforeEach(() => {
  const html = read('../index.html').toString();
  document.head.innerHTML = /<style>[\s\S]*<\/style>/.exec(html)![0];
  document.body.innerHTML = /<body[^>]*>([\s\S]*)<script/.exec(html)![1];
  Element.prototype.scrollIntoView = () => {}; // jsdom has none
  vi.stubGlobal('fetch', async () => new Response(read('../../../../data/examples/1tup.bcif')));
});
afterEach(async () => {
  for (const m of made) await m.dispose();
  document.head.innerHTML = document.body.innerHTML = '';
});

it('lists what is typed, leaves out what is dropped, and copies the order with its notes', async () => {
  const copied = vi.fn(async () => {});
  Object.defineProperty(navigator, 'clipboard', { configurable: true, value: { writeText: copied } });
  const [scan] = await start(`${location.origin}/1tup.bcif`);
  made = [scan];
  const variants = () => [...document.querySelectorAll('#variants th')].map((th) => th.textContent);
  expect(variants()).toEqual(['K120A', 'R248A', 'R273A']);
  // typed in the viewer's field, in the page's element
  const field = await vi.waitFor(() => {
    const input = document.querySelector<HTMLInputElement>('#field input');
    expect(input).not.toBeNull();
    return input!;
  });
  field.value = 'chain B and resi 276';
  field.dispatchEvent(new Event('input', { bubbles: true }));
  await vi.waitFor(() => expect(document.querySelector('#field button')).not.toBeNull());
  [...document.querySelectorAll<HTMLElement>('#field button')].find((b) => b.textContent!.includes('Add'))!.click();
  await vi.waitFor(() => expect(variants()).toEqual(['K120A', 'R248A', 'R273A', 'A276G']));
  document.querySelector<HTMLElement>('[aria-label="Leave out K120A"]')!.click();
  await vi.waitFor(() => expect(variants()).toEqual(['R248A', 'R273A', 'A276G']));
  document.querySelector<HTMLElement>('#copy')!.click();
  await vi.waitFor(() =>
    expect(copied).toHaveBeenCalledWith(
      'p53 core domain, numbering of PDB 1TUP\nR248A\tReaches into the minor groove\nR273A\tHolds the backbone phosphate\nA276G',
    ),
  );
});
