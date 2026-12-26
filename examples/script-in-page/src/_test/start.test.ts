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

// The example on its own page, with no graphics (jsdom has none): the picture follows the text, the file is read once.

const read = (path: string) => readFileSync(resolve(import.meta.dirname, path));

it('shows the commands, says a wrong line, writes an exercise and answers', async () => {
  document.body.innerHTML = /<body[^>]*>([\s\S]*)<script/.exec(read('../index.html').toString())![1];
  vi.spyOn(console, 'warn').mockImplementation(() => {});
  const asked = vi.fn(async () => new Response(read('../../../../data/examples/1cbs_full.bcif')));
  vi.stubGlobal('fetch', asked);
  const { view, show, count } = await start();
  // the canvas is what jsdom cannot make: nothing else is wrong
  expect((await view.ready).issues.map((i) => i.code)).toEqual(['struct.view.create-failed']);
  const text = document.querySelector('textarea')!;
  const said = () => document.getElementById('said')!.textContent;

  Object.defineProperty(text, 'scrollHeight', { value: 400 });
  document.querySelector<HTMLButtonElement>('button[value=pocket]')!.click();
  expect(text.scrollTop).toBe(400);
  expect(text.value).toMatch(/zoom resn REA, 8\nselect pocket/);
  await show();
  expect(await view.describe()).toMatch(/name: pocket, \d+ atoms/);
  // the name stays, nothing is left selected over the color
  expect((await view.plugin)!.models.selection.byStructure.value.size).toBe(0);
  text.value += '\ncolr red, pocket';
  await show();
  expect(said()).toMatch(/line 12: .*'colr'\nDid you mean color\?/);
  expect(await view.describe()).toMatch(/script: 11 PyMOL commands/);
  await count();
  expect(document.getElementById('answer')!.textContent).toMatch(/^1\d$/);

  // the reader's own color, then a line more; their undo takes back theirs alone
  const { commands } = (await view.plugin)!;
  text.value = text.value.replace('\ncolr red, pocket', '');
  await commands.run('representation.color', { target: 'ligand', color: 'lime' }, { origin: 'person' });
  text.value += '\nshow spheres, resi 111';
  await show();
  expect((await commands.run('history.undo', {}, { origin: 'person' })).ok).toBe(true);
  await vi.waitFor(async () => expect(await view.describe()).toMatch(/script: 12 PyMOL commands/));
  expect((await commands.run('history.undo', {}, { origin: 'person' })).ok).toBe(false);
  expect(asked).toHaveBeenCalledTimes(1);
  await view.dispose();
}, 60_000);
