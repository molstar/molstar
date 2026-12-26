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

it('opens on the page’s own tab, which follows what is clicked; no tab of those left out', async () => {
  const [host] = await start(File);
  made = [host];
  expect(await host.loaded).toMatchObject([{ ok: true }]);
  const tabs = [...document.querySelectorAll('#viewer [role="tab"]')].map((t) => t.getAttribute('aria-label'));
  expect(tabs.slice(0, 2)).toEqual(['Notes', 'Scene']);
  for (const gone of ['Home', 'State tree', 'Snapshots', 'Animation']) expect(tabs).not.toContain(gone);
  expect(host.shown.value).toBe('club.tab.notes');
  const note = await vi.waitFor(() => {
    const t = document.querySelector<HTMLTextAreaElement>('#viewer textarea');
    expect(t).not.toBeNull();
    return t!;
  });
  expect(note.hidden).toBe(true);
  const look = (target: string) => host.plugin.commands.run('focus.set', { target });
  await look('resi 10');
  expect(note.previousElementSibling!.textContent).toContain('10');
  note.value = 'by the door';
  note.dispatchEvent(new Event('input'));
  await look('resi 20');
  expect(note.value).toBe('');
  await look('resi 10');
  expect(note.value).toBe('by the door');
});
