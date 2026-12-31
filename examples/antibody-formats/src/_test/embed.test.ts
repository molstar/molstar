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
let made: readonly { dispose(): unknown }[] = [];
beforeEach(() => {
  document.body.innerHTML = /<body[^>]*>([\s\S]*)<script/.exec(read('../index.html').toString())![1];
  vi.stubGlobal('fetch', async (url: string | Request) => {
    const name = `${typeof url === 'string' ? url : url.url}`.split('/').pop();
    return new Response(read(`../../../../data/examples/antibody/${name}`));
  });
});
afterEach(async () => {
  for (const m of made) await m.dispose();
  document.body.innerHTML = '';
});

it('a format is loaded when it is asked for, and laid on the first', async () => {
  const [page] = await start((name) => `${location.origin}/${name}`);
  made = [page];
  const { plugin } = page;
  const structures = () => plugin.models.scene.roots.value.filter((n) => n.kind === 'structure');
  expect(structures()).toHaveLength(1);
  const buttons = [...document.querySelectorAll<HTMLButtonElement>('#formats button')];
  expect(buttons.map((b) => b.textContent)).toHaveLength(6);

  const about = () => document.getElementById('about')!.textContent;
  buttons.find((b) => b.textContent === 'Masked Fab')!.click();
  await vi.waitFor(() => expect(about()).toMatch(/lies 0\.\d Å from the Fab's/), { timeout: 20_000 });
  expect(structures()).toHaveLength(2);
  const domains = [...document.querySelectorAll('#drawing .domain')].map((d) => d.getAttribute('aria-label'));
  expect(domains).toEqual(expect.arrayContaining(['trastuzumab VH', 'trastuzumab VL', 'VHH']));

  // (jsdom has no graphics, and that is said)
  const wrong = plugin.log.entries.value.filter((e) => e.kind === 'warning' || e.kind === 'error');
  expect(wrong.filter((e) => e.code !== 'struct.view.create-failed')).toEqual([]);
});
