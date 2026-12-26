// @vitest-environment jsdom
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A load under way in the viewer (viewer › Scene › Tree, Loads; Stage › Status): one sign for it, the ✕ that stops it,
// Home's button, Scene's rows. A real plugin over a server whose answers wait.

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterEach, beforeEach, expect, it, vi } from 'vitest';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testSecurityDefaults } from '@molstar/struct-plugin/security/policy';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { microtasks, mountViewer } from './fixture.js';

const cif = readFileSync(resolve(import.meta.dirname, '../../../../../data/examples/1crn.cif'));
let answers: Map<string, () => void>;
let stopped: string[];
let plugin: StructPlugin;
let m: Awaited<ReturnType<typeof mountViewer>>;

/** A load whose work does not end when it is stopped. */
const Hangs = {
  id: 'hangs',
  title: 'Hangs',
  commands: () => [
    {
      id: 'test.hangs',
      title: 'Hang',
      category: 'Test',
      effect: 'commit' as const,
      loads: () => '4HNG',
      run: () => new Promise<never>(() => {}),
    },
  ],
};

beforeEach(async () => {
  answers = new Map();
  stopped = [];
  vi.stubGlobal('fetch', async (input: string | Request, init?: RequestInit) => {
    const name = (typeof input === 'string' ? input : input.url).split('/').pop()!;
    const signal = init?.signal ?? (typeof input === 'string' ? undefined : input.signal);
    await new Promise<void>((go, stop) => {
      answers.set(name, go);
      signal?.addEventListener('abort', () => {
        stopped.push(name);
        stop(new DOMException('aborted', 'AbortError'));
      });
    });
    return name.startsWith('9') ? new Response('', { status: 404 }) : new Response(cif);
  });
  plugin = await testStructPlugin({
    features: [...DefaultStructPluginSpec().features, Hangs],
    replace: true,
    config: {
      data: {
        entries: { pdb: { label: 'PDB', url: 'https://a.test/{id_lower}.cif', format: 'mmcif', binary: false } },
      },
      security: { test: testSecurityDefaults({ hosts: ['a.test'] }) },
    } as never,
    assets: () => ({ manager: new DefaultAssetManager() }),
  });
  m = await mountViewer(plugin);
});
afterEach(async () => {
  await m.close();
  await plugin.dispose();
});

const shown = async (check: () => unknown) => {
  await vi.waitUntil(async () => {
    await microtasks();
    return !!check();
  }, 5000);
};
const button = (name: string) =>
  [...document.querySelectorAll<HTMLButtonElement>('button')].find((b) =>
    [b.getAttribute('aria-label'), b.title, b.textContent?.trim()].includes(name),
  );
const load = (ids: string) => plugin.commands.run('data.load-entry', { ids }, { origin: 'person' });
const pills = () => m.viewer.status.tasks.value.filter((t) => !t.parent).map((t) => t.label);
const row = (label: string) =>
  [...m.el.querySelectorAll<HTMLElement>('[role="treeitem"]')].find((r) => r.textContent?.startsWith(label));

it('one pill for a load, by its name; its ✕ stops the request, and nothing is left or told', async () => {
  const run = load('1crn');
  await shown(() => answers.has('1crn.cif') && button('Cancel Loading 1CRN'));
  expect(pills()).toEqual(['Loading 1CRN']);
  expect(m.el.textContent).not.toContain('a.test');
  button('Cancel Loading 1CRN')!.click();
  expect(await run).toMatchObject({ ok: false, code: 'aborted' });
  await microtasks();
  expect(stopped).toEqual(['1crn.cif']);
  expect(pills()).toEqual([]);
  expect(plugin.models.loads.state.value).toEqual([]);
  expect(m.viewer.status.current.value).toBeUndefined();
  expect(plugin.issues.value).toEqual([]);
});

it("Home's button is free for the next load once the one it started is on its way", async () => {
  await m.viewer.run('view.open', { view: 'home' });
  await shown(() => button('Load'));
  const input = m.el.querySelector<HTMLInputElement>('[data-well="data.load-entry"] input')!;
  for (const id of ['1crn', '1cbs']) {
    input.value = id;
    input.dispatchEvent(new Event('change', { bubbles: true }));
    await shown(() => button('Load') && !button('Load')!.disabled);
    button('Load')!.click();
    await shown(() => answers.has(`${id}.cif`));
  }
  await shown(() => pills().length === 2);
  expect(pills()).toEqual(['Loading 1CRN', 'Loading 1CBS']);
});

it('Scene: a row from the press on, with Cancel; the one behind it says after which; a failed one Retry and Dismiss', async () => {
  await m.viewer.run('view.open', { view: 'scene' });
  void load('1crn');
  const second = load('1cbs');
  const failing = load('9xyz');
  await shown(() => answers.size === 3 && row('1CRN') && row('1CBS') && row('9XYZ'));
  expect(row('1CRN')!.textContent).toContain('loading');
  answers.get('1cbs.cif')!();
  await shown(() => row('1CBS')?.textContent?.includes('after 1CRN'));
  button('Cancel loading 1CBS')!.click();
  expect(await second).toMatchObject({ ok: false, code: 'aborted' });
  // (its place is kept while others load)
  await shown(() => row('1CBS')?.textContent?.includes('stopped'));
  answers.get('9xyz.cif')!();
  expect((await failing).ok).toBe(false);
  await shown(() => button('Retry loading 9XYZ'));
  answers.delete('9xyz.cif');
  button('Retry loading 9XYZ')!.click();
  await shown(() => answers.has('9xyz.cif') && button('Cancel loading 9XYZ'));
  const named = () => [...m.el.querySelectorAll('[role="treeitem"]')].filter((r) => r.textContent?.startsWith('9XYZ'));
  expect(named()).toHaveLength(1);
  answers.get('9xyz.cif')!();
  await shown(() => button('Dismiss 9XYZ'));
  button('Dismiss 9XYZ')!.click();
  await shown(() => row('9XYZ')?.textContent?.includes('dismissed'));
  answers.get('1crn.cif')!();
  await shown(() => plugin.models.scene.roots.value.length === 1 && !plugin.models.loads.state.value.length);
  await shown(() => !row('9XYZ') && !row('1CBS'));
});

it('one that does not stop at once says it is stopping, in its row and its pill, with nothing more to press', async () => {
  void plugin.commands.run('test.hangs' as never, {} as never, { origin: 'person' });
  await shown(() => plugin.models.loads.state.value[0]?.state === 'building');
  await shown(() => button('Cancel Loading 4HNG'));
  button('Cancel Loading 4HNG')!.click();
  await shown(() => pills().includes('Stopping 4HNG…'));
  // its ✕ stays where it is, with its focus, and does no more
  expect(button('Cancel Loading 4HNG')).toMatchObject({ hidden: false });
  expect(button('Cancel Loading 4HNG')!.getAttribute('aria-disabled')).toBe('true');
  expect(plugin.models.loads.state.value.map((l) => l.state)).toEqual(['stopping']);
});

/** The tree's rows as they are read, each time they change until `until`. */
async function rowsUntil(until: Promise<unknown>) {
  const seen: string[][] = [];
  let isOver = false;
  void until.then(() => (isOver = true));
  while (!isOver) {
    const now = [...m.el.querySelectorAll<HTMLElement>('[role="treeitem"]')].map((r) => r.textContent ?? '');
    if (JSON.stringify(now) !== JSON.stringify(seen.at(-1))) seen.push(now);
    await new Promise((r) => setTimeout(r, 0));
  }
  return seen;
}
const at = (rows: readonly string[], label: string) => rows.findIndex((r) => r.startsWith(label));

it('a load’s row stays where it is until it is gone: what it builds shows in its place once it is there', async () => {
  await m.viewer.run('view.open', { view: 'scene' });
  const first = load('1crn');
  await shown(() => answers.has('1crn.cif') && row('1CRN'));
  answers.get('1crn.cif')!();
  await first;
  await microtasks();
  const run = load('1cbs');
  await shown(() => answers.has('1cbs.cif') && row('1CBS'));
  const place = at((await rowsUntil(Promise.resolve())).at(-1) ?? [], '1CBS');
  answers.get('1cbs.cif')!();
  const seen = await rowsUntil(run);
  await microtasks();
  const roots = () => [...m.el.querySelectorAll<HTMLElement>('[aria-level="1"]')].map((r) => r.textContent ?? '');
  expect(place).not.toBe(0);
  const loading = seen.filter((rows) => rows.some((r) => r.startsWith('1CBS') && r.includes('loading')));
  expect(new Set(loading.map((rows) => at(rows, '1CBS')))).toEqual(new Set(loading.length ? [place] : []));
  // (the file says 1CRN of itself: two of them, no more, and never beside its load's row)
  for (const rows of loading) expect(rows.filter((r) => /^(#\d )?1CRN/.test(r))).toHaveLength(1);
  expect(roots()).toHaveLength(2);
});

it('one that waits behind it keeps its place: what landed takes one row, and opens when all are there', async () => {
  await m.viewer.run('view.open', { view: 'scene' });
  const first = load('1crn');
  const second = load('1cbs');
  await shown(() => answers.size === 2 && row('1CBS'));
  const place = () =>
    [...m.el.querySelectorAll<HTMLElement>('[role="treeitem"]')].findIndex((r) => r.textContent?.startsWith('1CBS'));
  expect(place()).toBe(1);
  answers.get('1crn.cif')!();
  await first;
  await microtasks();
  expect(place()).toBe(1);
  expect(row('1CRN')!.getAttribute('aria-expanded')).toBe('false');
  answers.get('1cbs.cif')!();
  await second;
  await shown(() => row('#1 1CRN')?.getAttribute('aria-expanded') === 'true');
});

it('one stopped leaves its place while others load: their ✕ stay where they are; it goes with the last', async () => {
  await m.viewer.run('view.open', { view: 'scene' });
  const runs = ['1crn', '1cbs', '9xyz'].map((id) => load(id));
  await shown(() => answers.size === 3 && row('9XYZ'));
  const rows = () => [...m.el.querySelectorAll<HTMLElement>('[role="treeitem"]')].map((r) => r.textContent ?? '');
  button('Cancel loading 1CRN')!.click();
  await runs[0];
  await shown(() => row('1CRN')?.textContent?.includes('stopped'));
  expect(rows().map((r) => r.slice(0, 4))).toEqual(['1CRN', '1CBS', '9XYZ']);
  expect(row('1CRN')!.querySelector('button')).toBeNull();
  // (what lands takes the place of its own row)
  answers.get('1cbs.cif')!();
  await runs[1];
  await microtasks();
  expect(at(rows(), '9XYZ')).toBe(2);
  button('Cancel loading 9XYZ')!.click();
  await runs[2];
  await shown(() => !row('9XYZ'));
  expect(rows().join()).not.toContain('stopped');
});

it('a session file’s row stays while what was there goes', async () => {
  await m.viewer.run('view.open', { view: 'scene' });
  const first = load('1crn');
  await shown(() => answers.has('1crn.cif'));
  answers.get('1crn.cif')!();
  await first;
  const saved = (await plugin.commands.run('session.save', {})) as unknown as { value: { bytes: Uint8Array } };
  await microtasks();
  answers.delete('1crn.cif');
  const file = new File([saved.value.bytes as Uint8Array<ArrayBuffer>], 'my.molsx');
  const run = plugin.commands.run('data.load-files', { files: [file] } as never, { origin: 'person' });
  await shown(() => answers.has('1crn.cif'));
  const before = [...m.el.querySelectorAll<HTMLElement>('[role="treeitem"]')].map((r) => r.textContent ?? '');
  answers.get('1crn.cif')!();
  const seen = [before, ...(await rowsUntil(run))].filter((rows) => at(rows, 'my.molsx') >= 0);
  expect(new Set(seen.map((rows) => at(rows, 'my.molsx'))).size).toBe(1);
  expect(await run).toMatchObject({ ok: true });
});

it('by the keyboard: the focus on a ✕ is on what came once the load is over', async () => {
  await m.viewer.run('view.open', { view: 'scene' });
  const run = load('1crn');
  await shown(() => answers.has('1crn.cif') && button('Cancel loading 1CRN'));
  button('Cancel loading 1CRN')!.focus();
  answers.get('1crn.cif')!();
  await run;
  await microtasks();
  expect(document.activeElement?.closest('[role="treeitem"]')?.textContent).toMatch(/^1CRN/);
});

it('the focus on a ✕ stays as the load is being stopped', async () => {
  await m.viewer.run('view.open', { view: 'scene' });
  void plugin.commands.run('test.hangs' as never, {} as never, { origin: 'person' });
  await shown(() => plugin.models.loads.state.value[0]?.state === 'building' && button('Cancel loading 4HNG'));
  const cancel = button('Cancel loading 4HNG')!;
  cancel.focus();
  cancel.click();
  await shown(() => row('4HNG')?.textContent?.includes('stopping'));
  expect(document.activeElement).toBe(cancel);
});

it('the focus on a ✕ stays when the load fails: it is Dismiss', async () => {
  await m.viewer.run('view.open', { view: 'scene' });
  const run = load('9xyz');
  await shown(() => answers.has('9xyz.cif') && button('Cancel loading 9XYZ'));
  const cancel = button('Cancel loading 9XYZ')!;
  cancel.focus();
  answers.get('9xyz.cif')!();
  await run;
  await shown(() => button('Dismiss 9XYZ'));
  expect(document.activeElement).toBe(button('Dismiss 9XYZ'));
});
