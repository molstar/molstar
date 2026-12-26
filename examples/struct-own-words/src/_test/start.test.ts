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

// The example on its own page, with no graphics (jsdom): its words in what a reader types.

const read = (path: string) => readFileSync(resolve(import.meta.dirname, path));
let made: { dispose(): unknown } | undefined;
beforeEach(() => {
  document.body.innerHTML = /<body[^>]*>([\s\S]*)<script/.exec(read('../index.html').toString())![1];
  vi.stubGlobal('fetch', async () => new Response(read('../../../../data/examples/1cbs_full.bcif')));
});
afterEach(async () => {
  await made?.dispose();
  document.body.innerHTML = '';
});

it('reads the page’s words in its field and its commands', async () => {
  const [view] = await start(`${location.origin}/1cbs_full.bcif`);
  made = view;
  expect(await view.loaded).toMatchObject([{ ok: true }]);
  const count = (text: string) => view.plugin.targets.resolve(text).count.residues;
  const said = document.querySelector('#said')!;
  for (const example of document.querySelectorAll<HTMLButtonElement>('.examples button')) {
    example.click();
    await vi.waitFor(() => expect(said.textContent).toBe(`${count(example.textContent!)} residues`));
    expect(count(example.textContent!)).toBeGreaterThan(0);
  }
  expect(count('role anchor')).toBe(3);
  expect(await view.color('role ancor and pokcet', '#fff')).toContain("Did you mean 'pocket'?");
  expect(await view.command('pocketview organic, 6')).toMatchObject({ ok: true });
  expect(await view.command('paint role anchor, red')).toMatchObject({ ok: true, message: 'Painted 3 residues' });
});
