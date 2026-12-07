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
import { loadSceneOther } from '@molstar/struct-viewer/views/scene/scene-other';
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
  await setImmediate(); // node's: the fake timers below never hold it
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
const body = () =>
  (scene().querySelector('[data-scene-inspector]') as HTMLElement).querySelector<HTMLElement>(
    `[data-struct-other-body="${MembraneRowId}"]`,
  );
const button = (root: HTMLElement, name: string) =>
  [...root.querySelectorAll<HTMLButtonElement>('button')].find(
    (b) => b.getAttribute('aria-label') === name || b.textContent?.trim() === name,
  );
/** A form field's control by its label (the form labels by `aria-labelledby`). */
const control = (root: HTMLElement, label: string) => {
  const head = [...root.querySelectorAll<HTMLElement>('[id]')].find((e) => e.textContent?.trim() === label)!;
  return root.querySelector<HTMLElement>(`[aria-labelledby="${head.id}"]`)!;
};
const click = async (b: HTMLElement | undefined) => {
  b!.click();
  flush();
  await settle();
};

describe("ANVIL's Scene other row", () => {
  it('1CRN: the stub row, then Show places the membrane (its thickness the line); the look and Fit… in the body', async () => {
    await crambin();
    expect(membraneRow()!.textContent).toContain('Membrane');
    expect(plugin!.extensions.list.value.find((e) => e.id === 'anvil')?.state).toBe('stub');
    await click(membraneRow());
    expect(await plugin!.extensions.load('anvil')).toEqual({ ok: true });
    await settle();
    expect(membraneRow()!.textContent).toContain('Show computes it here');
    expect(body()!.textContent).toContain('computed here with ANVIL');
    await click(button(body()!, 'Show'));
    expect(membraneRow()!.textContent).toMatch(/\d+(\.\d)? Å thick/);
    // the look: Planes, Rims, Dashed rims, Opacity; a switch is one command (debounced: one step at release)
    const dashed = control(body()!, 'Dashed rims');
    expect(dashed.getAttribute('aria-checked')).toBe('false');
    expect(control(body()!, 'Opacity')).toBeDefined();
    // a body's edit waits 300 ms after the last change (one step at release): faked, not waited
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    dashed.click();
    flush();
    // a second field within the wait: both kept (the edit carries the whole form)
    control(body()!, 'Rims').click();
    flush();
    vi.advanceTimersByTime(300);
    vi.useRealTimers();
    await settle();
    expect(control(body()!, 'Dashed rims').getAttribute('aria-checked')).toBe('true');
    const look = (plugin!.models.ext.anvil as { membrane: MembraneModel }).membrane.row(structure()).value.look;
    expect(look).toMatchObject({ dashed: true, planes: true, rims: false });
    // Fit… opens `anvil.fit`'s form in the command menu, its values the membrane's settings
    expect(button(body()!, 'Fit…')).toBeDefined();
    // the eye hides it: Off, its thickness kept
    expect(button(membraneRow()!, 'Visibility of Membrane')!.getAttribute('aria-pressed')).toBe('true');
    await click(button(membraneRow()!, 'Visibility of Membrane'));
    expect(button(membraneRow()!, 'Visibility of Membrane')!.getAttribute('aria-pressed')).toBe('false');
    expect(membraneRow()!.textContent).toMatch(/Off · \d+(\.\d)? Å thick/);
  });

  it('EC-222: no row for a structure without a protein chain of 15 residues (a ligand only)', async () => {
    await open(() => plugin!.api.data.loadData({ data: hemeCif(), format: 'mmcif' }, { origin: 'host' }));
    expect(membraneRow()).toBeUndefined();
  });
});
