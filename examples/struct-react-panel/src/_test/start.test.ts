// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterEach, beforeEach, expect, it, vi } from 'vitest';
import { startPlain, startReact } from '../start.js';

// The two panels on their own page, with no graphics (jsdom): each drives the scene and follows it.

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

it.each([
  ['plain', startPlain, '#panel'],
  ['React', startReact, '#react aside'],
])('%s: a box a component, which hides it and follows it', async (_, start, at) => {
  made = await start(File);
  const boxes = () =>
    Object.fromEntries(
      [...document.querySelectorAll(`${at} label`)].map((l) => [l.textContent!.trim(), l.querySelector('input')!]),
    );
  await vi.waitFor(() => expect(Object.keys(boxes())).toEqual(['Polymer', 'Ligand', 'Water']), 10_000);
  expect(boxes().Ligand.checked).toBe(true);
  boxes().Ligand.click();
  await vi.waitFor(() => expect(boxes().Ligand.checked).toBe(false));
  expect(boxes().Polymer.checked).toBe(true);
});

it('a component removed takes its box with it', async () => {
  const [canvas] = await startPlain(File);
  made = [canvas];
  const { commands, models } = canvas.plugin;
  const boxes = () => [...document.querySelectorAll('#panel label')].map((l) => l.textContent!.trim());
  await vi.waitFor(() => expect(boxes()).toHaveLength(3), 10_000);
  const [structure] = models.scene.roots.value;
  const water = models.scene.children(structure.id).value.find((c) => c.label === 'Water')!;
  expect(await commands.run('component.remove', { ref: water.id })).toMatchObject({ ok: true });
  await vi.waitFor(() => expect(boxes()).toEqual(['Polymer', 'Ligand']));
});
