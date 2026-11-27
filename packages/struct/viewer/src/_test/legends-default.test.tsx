// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { flush } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructViewerSpec } from '../index.js';
import { legendsShown } from '../views/looks/stage-looks.js';
import { showRepresentationLegend } from '../views/looks/theme-help.js';
import { defaultPlugin, load1cbs, microtasks, mountViewer } from './fixture.js';

// Legends are off until asked for (viewer › Looks › Legends): a fresh viewer draws none, and one Show legend draws
// its own.

let plugin: StructPlugin;
let el: HTMLElement;
let close: () => Promise<void>;
beforeAll(async () => {
  plugin = await defaultPlugin();
  ({ el, close } = await mountViewer(plugin));
  await load1cbs(plugin);
});
afterAll(async () => {
  await close();
  await plugin.dispose();
});

describe('legends off by default', () => {
  it('the spec says off; a fresh viewer draws no legend; a Show legend draws its representation’s', async () => {
    expect(DefaultStructViewerSpec().legends).toMatchObject({ show: false });
    await plugin.commands.run('representation.color-by', { target: 'all', theme: 'element-symbol' });
    await plugin.settle();
    await microtasks(8);
    expect(plugin.models.lookMenu.legends.value.length).toBeGreaterThan(0);
    expect(el.querySelectorAll('[data-struct-legend]')).toHaveLength(0);
    const repr = plugin.models.scene.roots.value.length
      ? plugin.models.lookMenu.legends.value[0].representations[0]
      : undefined;
    expect(repr).toBeDefined();
    await showRepresentationLegend(
      plugin,
      (id, args) => plugin.commands.run(id, args ?? {}, { origin: 'person' }),
      repr!,
      true,
    );
    await plugin.settle();
    await microtasks(8);
    flush();
    expect(el.querySelectorAll('[data-struct-legend]')).toHaveLength(1);
  });
});

describe('a host spec without `show`', () => {
  it('`legends: { max: 2 }` leaves legends off everywhere: the stage, the Scene menu’s row, view.legends toggling on', async () => {
    const own = await defaultPlugin();
    const m = await mountViewer(own, { ...DefaultStructViewerSpec(), legends: { max: 2 } });
    try {
      await load1cbs(own);
      await own.commands.run('representation.color-by', { target: 'all', theme: 'element-symbol' });
      await own.settle();
      await microtasks(8);
      expect(own.models.lookMenu.legends.value.length).toBeGreaterThan(0);
      expect(m.el.querySelectorAll('[data-struct-legend]')).toHaveLength(0);
      expect(legendsShown(own).value).toBe(false);
      expect(legendsShown(own, { max: 2 }).value).toBe(false);
      // toggled once: on (it was off)
      await own.commands.run('view.legends', {});
      expect(legendsShown(own).value).toBe(true);
    } finally {
      await m.close();
      await own.dispose();
    }
  });
});
