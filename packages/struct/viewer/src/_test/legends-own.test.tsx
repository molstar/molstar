// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import type { StructPlugin } from '@molstar/struct-plugin';
import { flush } from '@molstar/ui/dom';
import { representationLegendShown, showRepresentationLegend } from '../views/looks/theme-help.js';
import { defaultPlugin, load1cbs, microtasks, mountViewer } from './fixture.js';

// One representation's Show legend shows that legend alone, and Hide takes it away with nothing left behind (viewer ›
// Looks › Legends).

let plugin: StructPlugin;
let el: HTMLElement;
let close: () => Promise<void>;
let chain: string;
let element: string;
beforeAll(async () => {
  plugin = await defaultPlugin();
  ({ el, close } = await mountViewer(plugin));
  await load1cbs(plugin);
  [chain, element] = [reprOf('chain-id'), reprOf('element-symbol')];
});
afterAll(async () => {
  await close();
  await plugin.dispose();
});

const settle = async () => {
  await plugin.settle();
  await microtasks();
  flush();
};
const titles = () => [...el.querySelectorAll('[data-struct-legend]')].map((e) => e.getAttribute('data-struct-legend'));
const reprOf = (theme: string) =>
  plugin.models.lookMenu.legends.value.find((l) => l.theme === theme)!.representations[0];
const show = async (ref: string, on: boolean) => {
  await showRepresentationLegend((id, args) => plugin.commands.run(id, args ?? {}, { origin: 'person' }), ref, on);
  await settle();
};

describe("one representation's legend", () => {
  it('shows alone, hides alone; the others’ never come with it', async () => {
    expect(titles()).toEqual([]);
    await show(chain, true);
    expect(titles()).toHaveLength(1);
    expect(titles()[0]).toMatch(/^chain-id:/);
    expect(representationLegendShown(plugin, element).value).toBe(false);
    await show(element, true);
    expect(titles()).toHaveLength(2);
    await show(chain, false);
    expect(titles()).toHaveLength(1);
    expect(titles()[0]).toMatch(/^element-symbol:/);
    await show(element, false);
    expect(titles()).toEqual([]);
    // nothing is kept as a preference of the person's
    expect(plugin.models.settings.group('layout').value.legends).toBeUndefined();
  });

  it('Hide legends takes the ones shown alone too; Show legends shows all', async () => {
    await show(chain, true);
    await plugin.commands.run('view.legends', {});
    await settle();
    expect(titles()).toEqual([]);
    await plugin.commands.run('view.legends', { show: true });
    await settle();
    expect(titles().length).toBeGreaterThan(1);
    // with all of them on, one is hidden alone; Show legends brings it back
    await show(chain, false);
    expect(titles().some((t) => t!.startsWith('chain-id:'))).toBe(false);
    expect(titles().length).toBeGreaterThan(0);
    await plugin.commands.run('view.legends', { show: true });
    await settle();
    expect(titles().some((t) => t!.startsWith('chain-id:'))).toBe(true);
  });
});
