// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { expect, it, vi } from 'vitest';
import { start } from '../start.js';

// The example on its own page, with no graphics (jsdom has none): its rows and its scene follow each other.

const read = (path: string) => readFileSync(resolve(import.meta.dirname, path));

it('shows the carrier; a row picked colors its residue and keeps the rest', async () => {
  document.body.innerHTML = /<body[^>]*>([\s\S]*)<script/.exec(read('../index.html').toString())![1];
  vi.spyOn(console, 'warn').mockImplementation(() => {});
  const asked = vi.fn(async () => new Response(read('../../../../data/examples/1cbs_full.bcif')));
  vi.stubGlobal('fetch', asked);
  const { view, pick } = start();
  // the canvas is what jsdom cannot make: nothing else is wrong
  expect((await view.ready).issues.map((i) => i.code)).toEqual(['struct.view.create-failed']);
  const { models } = (await view.plugin)!;
  const roots = () => models.scene.roots.value.map((n) => [n.id, n.state]);
  const [first] = roots();
  expect(first[1]).toBe('ok');
  const parts = () => models.scene.children(first[0]).value.map((n) => n.id);
  const before = parts();
  // the protein, the acid, its three contacts, what the camera looks at
  expect(before).toHaveLength(6);

  document.querySelector<HTMLButtonElement>('#contacts button')!.click();
  expect(document.querySelectorAll('[aria-pressed="true"]').length).toBe(1);
  expect((await pick(134)).issues).toHaveLength(1);
  expect(parts()).toEqual(before);
  expect(roots()).toEqual([first]);
  expect(document.querySelector('[aria-pressed="true"]')?.textContent).toContain('Tyrosine 134');
  expect(asked).toHaveBeenCalledTimes(1);
  await view.dispose();
  expect(document.getElementById('picture')!.childElementCount).toBe(0);
}, 30_000);
