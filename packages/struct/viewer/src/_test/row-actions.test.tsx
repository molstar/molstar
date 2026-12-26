/** @jsxImportSource @molstar/ui/dom */
// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { ccp4Map, densityServerCif, recordingAssets, testStructPlugin } from '@molstar/struct-plugin/testing';
import { flush } from '@molstar/ui/dom';
import { fakeFont, load1cbs, microtasks, mountViewer } from './fixture.js';

const header = JSON.stringify({
  formatVersion: '1.0.0',
  axisOrder: [0, 1, 2],
  origin: [0, 0, 0],
  dimensions: [1, 1, 1],
  spacegroup: { number: 1, size: [16, 16, 16], angles: [90, 90, 90], isPeriodic: false },
  channels: ['2FO-FC', 'FO-FC'],
  valueType: 'float32',
  blockSize: 96,
  sampling: [
    {
      byteOffset: 0,
      rate: 1,
      sampleCount: [9, 9, 9],
      valuesInfo: [
        { mean: 0, min: -1, max: 1, sigma: 0.25 },
        { mean: 0, min: -1, max: 1, sigma: 0.25 },
      ],
    },
  ],
  availablePrecisions: [{ precision: 0, maxVoxels: 1_000_000 }],
  isAvailable: true,
});
let plugin: StructPlugin;
let font: () => void;
let m: Awaited<ReturnType<typeof mountViewer>>;
beforeAll(async () => {
  font = fakeFont();
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    config: { volume: { streaming: { server: 'fixture:ds' } } },
    assets: recordingAssets((url) =>
      url === 'fixture:ds/x-ray/1cbs'
        ? header
        : url.startsWith('fixture:ds/x-ray/1cbs/')
          ? densityServerCif()
          : undefined,
    ),
  });
  await load1cbs(plugin);
  const run = async (id: string, args: object) => {
    const r = await (
      plugin.commands as unknown as { run(i: string, a: object): Promise<{ ok: boolean; message?: string }> }
    ).run(id, args);
    if (!r.ok) throw new Error(`${id}: ${r.message}`);
  };
  const s = plugin.models.scene.roots.value[0].id;
  await run('volume.set-streaming', { structure: s });
  plugin.models.scene.registerKind({
    kind: 'shape',
    // (measurements are shapes too: theirs is matched after a registered kind)
    match: (c) => c.objectType === 'Shape 3D' && !/structure-selections/.test(c.transformer),
    parent: () => undefined,
    label: () => 'Test shape',
  });
  await run('structure.show-unit-cell', { structure: s, visible: true });
  await run('measurement.add', { kind: 'distance', targets: ['A:10', 'A:20'] });
  await run('data.load-volume', { file: ccp4Map('blob.ccp4') });
  await run('focus.set', { target: 'A:30' });
  await plugin.settle();
  m = await mountViewer(plugin);
  await m.viewer.run('view.open', { view: 'scene' });
  await settle();
});
afterAll(async () => {
  await m?.close();
  font?.();
  await plugin?.dispose();
});
const settle = async () => {
  for (let i = 0; i < 4; i++) {
    await m.viewer.settle();
    await microtasks();
    await new Promise((r) => setTimeout(r, 0));
    flush();
  }
};
const scene = () => m.el.querySelector('[data-msui-view="core.tab.scene"]') as HTMLElement;
const text = (e: Element | null) => (e?.textContent ?? '').replace(/\s+/g, ' ').trim();
const rows = () => [...scene().querySelectorAll<HTMLElement>('[role="treeitem"]')];
const keyOf = (r: HTMLElement) => r.querySelector<HTMLElement>('[data-scene-key]')?.dataset.sceneKey ?? '';
const inspector = () => scene().querySelector<HTMLElement>('[data-scene-inspector]')!;
const menuItems = () => [...document.querySelectorAll('[role^="menuitem"]')].map((e) => text(e));
const press = (el: Element | null | undefined, key: string) =>
  el?.dispatchEvent(new KeyboardEvent('keydown', { key, bubbles: true }));

const Component =
  'Focus | Select | Add representation | Color… | Include the selection | Subtract the selection | Intersect with the selection | Clip this… | Slab through this… | Rename | Remove';
const Representation = 'Focus | Select | Clip this… | Slab through this… | Show legend | Remove';
const Entity = 'Focus | Add to the focus | Select';
const EntityBar = 'Focus | Select | Add to the focus';

/** A row (its text, or the end of its key), its menu, its bar: every action v5 and the menus before had, and the new. */
const Expected: readonly (readonly [row: RegExp, menu: string, bar: string])[] = [
  [/^1CBS/, 'Preset | Focus | Select | Make a component | Move… | Reset transform | Remove', 'Preset | Focus | Select'],
  [/\/entities$/, '', ''],
  [/\/entities\/1$/, Entity, EntityBar],
  [/\/entities\/1\/A$/, Entity, EntityBar],
  [/\/entities\/2\/B\/200$/, Entity, EntityBar],
  [
    /\/sequence$/,
    'Show the whole sequence | Add track | Style | Letter colors | Chains | Ligands and water | Follow automatically | Legend | Numbers | Lens',
    'Add track',
  ],
  [/\/components$/, 'Make a component', 'Make a component'],
  [/^Polymer/, Component, 'Focus | Select | Add | Color…'],
  [/^Cartoon/, Representation, 'Focus | Select | Show legend'],
  [/\/other$/, '', ''],
  [/^density:/, 'Stop streaming', 'Stop streaming'],
  [/^2Fo-Fc/, '', ''],
  [/^section:volumes$/, 'Load density…', 'Load density…'],
  [/^blob/, 'Add representation | Move… | Clip this… | Slab through this… | Remove', 'Add | Clip this…'],
  [/^Isosurface/, 'Remove', ''],
  [/^section:shapes$/, 'Load a file…', 'Load a file…'],
  [/^Test shape/, 'Move… | Remove', 'Move…'],
  [/^section:measurements$/, 'Measure…', 'Measure…'],
  [/^Distance/, 'Focus | Select its points | Edit in Selection | Remove', 'Focus | Edit in Selection'],
  [/^section:focus$/, '', 'Frame again | Keep this view | Clear focus'],
  [
    // (Clear focus and reset camera with a canvas)
    /^focus:current$/,
    'Frame again | Keep this view | Clear focus',
    'Frame again | Keep this view | Clear focus',
  ],
];

/** The menu a press or a right-click opened, read and closed. */
async function opened(open: () => void): Promise<string> {
  open();
  flush();
  await settle();
  const items = menuItems();
  press(document.querySelector('[role="menu"]'), 'Escape');
  await settle();
  return items.join(' | ');
}

describe('a row gives its actions', () => {
  // no particles here: their fixtures take gigabytes; their rows are in the same table (swarm-rows.test.ts)
  it('every kind of row: its "…", its right-click and its bar one list, Remove only in the menu, no empty inspector', {
    tags: ['medium'],
    timeout: 60_000,
  }, async () => {
    for (let n = 0; n < 6; n++)
      for (const r of rows())
        if (r.getAttribute('aria-expanded') === 'false') {
          press(r, 'ArrowRight');
          await settle();
        }
    const wrong: string[] = [];
    const seen = new Set<RegExp>();
    for (const key of rows().map(keyOf)) {
      const row = () => rows().find((x) => keyOf(x) === key)!;
      row().click();
      await settle();
      const name = text(row());
      const pane = inspector();
      if (!text(pane) || /Pick a row to see it here/.test(text(pane))) wrong.push(`${name}: an empty inspector`);
      const bar = [...pane.querySelectorAll('[data-scene-actions] button')].map(text).filter(Boolean);
      const more = row().querySelector('[data-row-more] button');
      const menu = more ? await opened(() => (more as HTMLElement).click()) : '';
      const byRight = await opened(() =>
        row().dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true })),
      );
      if (byRight !== menu) wrong.push(`${name}: right-click '${byRight}', "…" '${menu}'`);
      const inPane = pane.querySelector<HTMLElement>('[data-msui-pinned-header] [data-row-more] button');
      if (menu && (await opened(() => inPane?.click())) !== menu && !key.startsWith('section:focus'))
        wrong.push(`${name}: the inspector's "…" is another menu`);
      if (bar.length > 4 || bar.includes('Remove')) wrong.push(`${name}: bar ${bar.join(' | ')}`);
      const e = Expected.find(([r]) => r.test(name) || r.test(key));
      if (!e) continue;
      seen.add(e[0]);
      if (menu !== e[1]) wrong.push(`${name}: menu '${menu}', expected '${e[1]}'`);
      if (bar.join(' | ') !== e[2]) wrong.push(`${name}: bar '${bar.join(' | ')}', expected '${e[2]}'`);
    }
    expect(wrong).toEqual([]);
    expect(Expected.filter(([r]) => !seen.has(r)).map(([r]) => String(r))).toEqual([]);
  });
});
