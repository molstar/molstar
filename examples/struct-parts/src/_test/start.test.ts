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

// a canvas that failed (jsdom has no graphics) has no mark: here there is none to fail
vi.mock('@molstar/struct-viewer/host', async (load) => {
  const host = await load<typeof import('@molstar/struct-viewer/host')>();
  const createStructViewerHost: typeof host.createStructViewerHost = (target, init) =>
    host.createStructViewerHost(target, { ...init, canvasHost: null });
  return { ...host, createStructViewerHost };
});

// The example on its own page, with no graphics (jsdom).

const read = (path: string) => readFileSync(resolve(import.meta.dirname, path));
let made: readonly { dispose(): unknown }[] = [];
beforeEach(() => {
  document.body.innerHTML = /<body[^>]*>([\s\S]*)<script/.exec(read('../index.html').toString())![1];
  vi.stubGlobal('fetch', async () => new Response(read('../../../../data/examples/1cbs_full.bcif')));
});
afterEach(async () => {
  for (const m of made) await m.dispose();
  document.body.innerHTML = '';
});

const row = (text: string) =>
  [...document.querySelectorAll<HTMLElement>('#viewer [role="treeitem"]')].find((e) => e.textContent?.includes(text));

it('the page’s own mark loads the file; a representation’s inspector is one slider; two rows', async () => {
  const [host] = await start(`${location.origin}/1cbs_full.bcif`);
  made = [host];
  const { plugin, viewer } = host;
  const mark = await vi.waitFor(() => {
    const b = [...document.querySelectorAll('button')].find((e) => e.textContent === 'Open the club’s crystal');
    expect(b).toBeDefined();
    return b!;
  }, 5000);
  mark.click();
  await vi.waitFor(() => expect(plugin.models.scene.roots.value).toHaveLength(1), 10_000);
  await plugin.settle();
  await viewer.run('view.open', { view: 'scene' });
  const [structure] = plugin.models.scene.roots.value;
  const [polymer] = plugin.models.scene.children(structure.id, 'components').value;
  const [cartoon] = plugin.models.scene.children(polymer.id).value;
  (await vi.waitFor(() => row(polymer.label) ?? Promise.reject(new Error('no row')))).click();
  (await vi.waitFor(() => row(cartoon.label) ?? Promise.reject(new Error('no row')))).click();
  const slider = await vi.waitFor(() => {
    const i = document.querySelector<HTMLInputElement>('[data-struct-inspector-form] input[type="range"]');
    expect(i?.value).toBe('100');
    return i!;
  });
  slider.value = '40';
  slider.dispatchEvent(new Event('change'));
  await vi.waitFor(async () => {
    const { value } = (await plugin.commands.run('scene.read-node', { node: cartoon.id })) as {
      value: { params: { type: { params: { alpha: number } } } };
    };
    expect(value.params.type.params.alpha).toBe(0.4);
  });
  // a row's menu has no Remove
  row(polymer.label)!.dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true }));
  const rows = await vi.waitFor(() => {
    const all = [...document.querySelectorAll('[role="menuitem"]')].map((e) => e.textContent);
    expect(all.length).toBeGreaterThan(1);
    return all;
  });
  expect(rows.some((r) => r?.startsWith('Focus'))).toBe(true);
  expect(rows.some((r) => r?.startsWith('Remove'))).toBe(false);
  // an atom's menu needs a canvas to be opened: its row as the menu takes it
  const about = { plugin, run: viewer.run, target: 'resi 10' } as const;
  const copy = viewer.places.pieces.row('core.atom.copy', { id: 'copy', label: 'Copy address' }, () => about)!;
  expect(copy.label).toBe('Add to my notes');
  copy.run!();
  expect(document.querySelector<HTMLInputElement>('#notes')!.value).toBe('ILE 10 · Chain A ');
});
