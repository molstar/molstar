// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { setImmediate } from 'node:timers/promises';
import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { hemeCif, testStructPlugin } from '@molstar/struct-plugin/testing';
import { createStructViewer, DefaultStructViewerSpec, type StructViewer } from '@molstar/struct-viewer';
import { loadSceneOther } from '@molstar/struct-viewer/testing';
import { flush } from '@molstar/ui/dom';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { Anvil, type MembraneModel } from '../struct-plugin.js';
import { AnvilViews, MembraneRowId } from '../struct-viewer.js';

// ANVIL's Scene other row "Membrane" (the package's `_spec`, Viewer part) in jsdom: a real plugin and the real shell,
// both parts lazy as the app composes them; crambin (1CRN) placed locally, nothing read.

let plugin: StructPlugin | undefined;
let viewer: StructViewer | undefined;
let el: HTMLElement | undefined;
afterEach(async () => {
  await viewer?.dispose();
  await plugin?.dispose();
  el?.remove();
  plugin = viewer = el = undefined;
});

const settle = async () => {
  await viewer!.settle();
  await setImmediate();
  flush();
};

async function open(load: () => Promise<{ ok: boolean; message?: string }>) {
  await loadSceneOther();
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [Anvil],
  });
  el = document.createElement('div');
  document.body.append(el);
  viewer = await createStructViewer(plugin, el, { ...DefaultStructViewerSpec(), extensions: [AnvilViews] });
  const r = await load();
  if (!r.ok) throw new Error(r.message);
  await viewer.run('view.open', { view: 'scene' });
  await settle();
}
/** 1CRN read here (jsdom's URL is not Node's: the fixture port reads in Node only). */
const CrambinCif = readFileSync(
  fileURLToPath(new globalThis.URL('../../../../../data/examples/1crn.cif', import.meta.url).href),
  'utf8',
);
const crambin = () => open(() => plugin!.api.data.loadData({ data: CrambinCif, format: 'mmcif' }, { origin: 'host' }));

const structure = () => plugin!.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
const scene = () => el!.querySelector('[data-msui-view="core.tab.scene"]') as HTMLElement;
const membraneRow = () =>
  scene()
    .querySelector(`[data-scene-key="${structure()}/place:${MembraneRowId}"]`)
    ?.closest<HTMLElement>('[role="treeitem"]') ?? undefined;
const inspector = () => scene().querySelector('[data-scene-inspector]') as HTMLElement;
const body = () => inspector().querySelector<HTMLElement>(`[data-struct-other-body="${MembraneRowId}"]`);
const button = (root: HTMLElement, name: string) =>
  [...root.querySelectorAll<HTMLButtonElement>('button')].find(
    (b) => b.getAttribute('aria-label') === name || b.textContent?.trim() === name,
  );
const click = async (b: HTMLElement | undefined) => {
  b!.click();
  flush();
  await settle();
};

describe("ANVIL's Scene other row", () => {
  it('1CRN: off, what it does said; one press of its eye loads, computes and shows it, one row with its whole form', async () => {
    await crambin();
    expect(membraneRow()!.textContent).toContain('Computed here with ANVIL');
    const state = () => plugin!.extensions.list.value.find((e) => e.id === 'anvil')?.state;
    await click(membraneRow());
    expect(state()).toBe('stub');
    const steps = () => plugin!.models.history.steps.value.length;
    const before = steps();
    const eye = () => button(membraneRow()!, 'Visibility of Membrane')!;
    eye().click();
    flush();
    expect(membraneRow()!.textContent).toContain('Computing…');
    expect(eye().getAttribute('aria-pressed')).toBe('true');
    await plugin!.commands.transactions.idle();
    await settle();
    expect(membraneRow()!.textContent).toMatch(/\d+(\.\d)? Å thick/);
    expect(steps()).toBe(before + 1);
    // one row: its node is not listed again; picked elsewhere, the row is
    const membrane = (plugin!.models.ext.anvil as { membrane: MembraneModel }).membrane;
    const node = membrane.row(structure()).value.node!;
    expect(scene().querySelector(`[data-scene-key="${node}"]`)).toBeNull();
    // its whole form (v5's representation params), an edit one step
    await vi.waitFor(async () => {
      await settle();
      expect(inspector().querySelector('[data-node-form]')).toBeTruthy();
    }, 30_000);
    const form = inspector().querySelector<HTMLElement>('[data-node-form]')!;
    expect(form.textContent).toContain('Opacity');
    expect(button(body()!, 'Fit…')).toBeDefined();
    expect(button(body()!, 'Select embedded residues')).toBeDefined();
    // the eye hides it: Off, its thickness and its form kept
    await click(eye());
    expect(eye().getAttribute('aria-pressed')).toBe('false');
    expect(membraneRow()!.textContent).toMatch(/Off · \d+(\.\d)? Å thick/);
    expect(membrane.row(structure()).value.node).toBe(node);
    expect(inspector().querySelector('[data-node-form]')).toBeTruthy();
  });

  it('Undo while it computes undoes what was done before it; the membrane still comes, a step of its own', async () => {
    await crambin();
    const p = plugin!;
    const { steps } = p.models.history;
    expect((await p.commands.run('look.set', { values: { quality: 'low' } }, { origin: 'person' })).ok).toBe(true);
    const before = steps.value.length;
    button(membraneRow()!, 'Visibility of Membrane')!.click();
    flush();
    expect(membraneRow()!.textContent).toContain('Computing…');
    expect((await p.commands.run('history.undo', {}, { origin: 'person' })).ok).toBe(true);
    expect(steps.value.length).toBe(before - 1);
    await p.commands.transactions.idle();
    await settle();
    expect(membraneRow()!.textContent).toMatch(/\d+(\.\d)? Å thick/);
    expect(steps.value.length).toBe(before);
    expect((await p.commands.run('history.undo', {}, { origin: 'person' })).ok).toBe(true);
    await settle();
    expect(membraneRow()!.textContent).toContain('Off');
    expect(button(membraneRow()!, 'Visibility of Membrane')!.getAttribute('aria-pressed')).toBe('false');
  });

  it('EC-222: no row for a structure without a protein chain of 15 residues (a ligand only)', async () => {
    await open(() => plugin!.api.data.loadData({ data: hemeCif(), format: 'mmcif' }, { origin: 'host' }));
    expect(membraneRow()).toBeUndefined();
  });
});
