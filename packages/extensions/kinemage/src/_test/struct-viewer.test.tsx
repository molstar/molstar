// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { setImmediate } from 'node:timers/promises';
import { fileURLToPath } from 'node:url';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { createStructViewer, DefaultStructViewerSpec, type StructViewer } from '@molstar/struct-viewer';
import { flush } from '@molstar/ui/dom';
import { afterEach, describe, expect, it } from 'vitest';
import { Kinemage, type KinemageModel } from '../struct-plugin.js';
import { KinemageViews, loadKinemagePanel } from '../struct-viewer.js';

// The Kinemage rail tab (the package's `_spec`, Viewer part) in jsdom over a real
// plugin and the real shell, both parts lazy as the app composes them, on crambin's kinemage (`1crn.kin`).

const Crambin = readFileSync(
  fileURLToPath(new globalThis.URL('../../../../../data/examples/1crn.kin', import.meta.url).href),
  'utf8',
);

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
  if (viewer) await viewer.settle();
  else await plugin?.settle();
  await setImmediate();
  flush();
};

async function openPlugin() {
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [Kinemage],
  });
}
async function loadKin() {
  const r = await plugin!.api.data.loadFiles({
    files: [{ name: '1crn.kin', bytes: new Uint8Array(Buffer.from(Crambin, 'utf8')) }],
  });
  if (!r.ok) throw new Error(r.message);
  await settle();
}
const kinemages = () => (plugin!.models.ext as unknown as Record<string, KinemageModel>).kinemage.kinemages;

describe('the Kinemage rail tab (jsdom)', () => {
  it('is on the rail while a kinemage is loaded; its panel goes to views and toggles masters', async () => {
    await loadKinemagePanel();
    await openPlugin();
    el = document.createElement('div');
    document.body.append(el);
    viewer = await createStructViewer(plugin!, el, { ...DefaultStructViewerSpec(), extensions: [KinemageViews] });
    await settle();
    const railHas = () =>
      [...el!.querySelectorAll('[role="tab"], button')].some(
        (b) => b.getAttribute('aria-label') === 'Kinemage' || b.textContent?.trim() === 'Kinemage',
      );
    expect(railHas()).toBe(false);
    await loadKin();
    expect(railHas()).toBe(true);
    expect((await viewer.run('view.open', { view: 'kinemage' })).ok).toBe(true);
    await settle();
    const panel = el.querySelector<HTMLElement>('[data-kinemage-panel]')!;
    expect(panel).not.toBeNull();
    const rows = () => [...panel.querySelectorAll<HTMLElement>('[role="treeitem"]')];
    expect(
      rows()
        .map((r) => r.textContent)
        .join('|'),
    ).toContain('Overview');
    const row = (text: string) => rows().find((r) => r.textContent?.includes(text))!;
    // a master's eye: one name, pressed while on
    const eye = () =>
      row('sidechain').querySelector<HTMLButtonElement>('button[aria-label="Visibility of sidechain"]')!;
    expect(eye().getAttribute('aria-pressed')).toBe('true');
    expect(eye().hasAttribute('data-eye')).toBe(true);
    eye().click();
    await settle();
    expect(kinemages().value[0].masters.find((x) => x.name === 'sidechain')?.on).toBe(false);
    expect(eye().getAttribute('aria-pressed')).toBe('false');
    expect(row('Masters').textContent).toContain('4 of 5 on');
    // a view pressed: the camera at its center
    row('Disulfide Cys4-Cys32').click();
    await settle();
    expect(plugin!.models.camera.view().value.target).toEqual([8.942, 8.503, 8.893]);
    // the tree's keys as a single pick: Escape and Mod+A go on untouched, the pick kept (the app's Escape is then its last
    // rung, the focus or the selection cleared)
    expect(panel.querySelector('[role="tree"]')!.hasAttribute('aria-multiselectable')).toBe(false);
    expect(row('Disulfide Cys4-Cys32').getAttribute('aria-selected')).toBe('true');
    const seen: [KeyboardEvent, boolean][] = [];
    panel.addEventListener('keydown', (e) => seen.push([e, e.defaultPrevented]));
    const keys = [
      new KeyboardEvent('keydown', { key: 'a', ctrlKey: true, bubbles: true, cancelable: true }),
      new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }),
    ];
    for (const e of keys) row('Disulfide Cys4-Cys32').dispatchEvent(e);
    await settle();
    expect(seen).toEqual(keys.map((e) => [e, false]));
    expect(row('Disulfide Cys4-Cys32').getAttribute('aria-selected')).toBe('true');
    // Next frame in the toolbar
    const next = [...panel.querySelectorAll<HTMLButtonElement>('button')].find(
      (b) => b.textContent?.trim() === 'Next frame',
    )!;
    next.click();
    await settle();
    expect(row('Frames').textContent).toContain('CA trace · 2 of 2');
    // undone back to before the load: the tab leaves the rail
    for (let i = 0; i < 5 && kinemages().value.length; i++) {
      await plugin!.commands.run('history.undo');
      await settle();
    }
    expect(kinemages().value).toEqual([]);
    expect(railHas()).toBe(false);
  });
});
