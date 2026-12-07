// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { DefaultCanvasEffects } from '@molstar/graphics/canvas3d/effects/default';
import { DefaultPasses } from '@molstar/graphics/canvas3d/passes/default-passes';
import type { StructPlugin } from '@molstar/struct-plugin';
import { standInCanvasHost } from '@molstar/struct-plugin/testing-canvas';
import { flush } from '@molstar/ui/dom';
import { until } from '@molstar/test-harness/wait';
import { DefaultStructViewerSpec } from '../index.js';
import { EffectOrderModel } from '../views/looks/effect-order.js';
import { loadSettingsPanel } from '../views/settings/settings-tab.js';
import { defaultPlugin, key, microtasks, mountViewer } from './fixture.js';

// The effects' order in Settings (viewer › Looks › Canvas settings, What the canvas draws): one row opening the list
// of the chain's effects, ui's reorder (its grip's arrows move a row a place, the focus kept on the moved row's grip).

let plugin: StructPlugin;
let el: HTMLElement;
let close: () => Promise<void>;
beforeAll(async () => {
  plugin = await defaultPlugin();
  const host = () => standInCanvasHost([400, 300], { effects: DefaultCanvasEffects, passes: DefaultPasses }).host;
  ({ el, close } = await mountViewer(plugin, DefaultStructViewerSpec(), { canvasHost: host }));
  await loadSettingsPanel();
  expect((await plugin.commands.run('view.open', { view: 'core.tab.settings' })).ok).toBe(true);
  await until(async () => {
    await microtasks();
    await loadSettingsPanel();
    return !!el.querySelector('[data-effect-order-toggle]');
  });
  flush();
});
afterAll(async () => {
  await close();
  await plugin.dispose();
});

const toggle = () => el.querySelector<HTMLButtonElement>('[data-effect-order-toggle]')!;
const list = () => el.querySelector<HTMLElement>('[data-effect-order]');
const names = () => [...list()!.querySelectorAll('[data-id]')].map((r) => r.textContent);
const grip = (i: number) => list()!.querySelector<HTMLElement>(`[data-id="${i}"] [data-grip]`)!;
const settle = async () => {
  await plugin.settle();
  await microtasks();
  flush();
};

describe("the effects' order (one row, a list it opens)", () => {
  it('one row, Effect order: its control a disclosure saying how many effects; the list under it while open', async () => {
    expect(list()).toBeNull();
    const n = plugin.models.canvas.drawn.value!;
    expect(n.order).toBeTruthy();
    expect(toggle().getAttribute('aria-expanded')).toBe('false');
    toggle().click();
    flush();
    expect(toggle().getAttribute('aria-expanded')).toBe('true');
    expect(toggle().getAttribute('aria-controls')).toBe(list()!.id);
    expect(names()).toEqual(expect.arrayContaining(['Depth of field', 'Tone mapping', 'Antialiasing', 'Sharpening']));
    expect(toggle().textContent).toBe(`${names().length} effects`);
    // no slider per effect: the row is the only one of the order
    expect(
      el.querySelectorAll('[data-canvas-section="lighting"] input[type="range"][aria-label*="Sharpening"]'),
    ).toHaveLength(0);
  });

  it('ArrowDown on a grip moves its effect a place: one step, the focus on the moved row’s grip', async () => {
    const before = names();
    const steps = plugin.models.history.steps.value.length;
    grip(0).focus();
    key(grip(0), 'ArrowDown');
    await settle();
    expect(names()).toEqual([before[1], before[0], ...before.slice(2)]);
    expect(document.activeElement).toBe(grip(1));
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    // the last row's ArrowDown: nowhere to go, nothing moves, the focus stays
    const last = before.length - 1;
    grip(last).focus();
    key(grip(last), 'ArrowDown');
    await settle();
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    expect(document.activeElement).toBe(grip(last));
    // undone: the list follows the look
    await plugin.commands.run('history.undo', {});
    await settle();
    expect(names()).toEqual(before);
  });

  it('closed by its control: the list goes, the focus stays on the control', async () => {
    toggle().focus();
    toggle().click();
    flush();
    expect(list()).toBeNull();
    expect(document.activeElement).toBe(toggle());
    expect(toggle().getAttribute('aria-expanded')).toBe('false');
  });
});

describe("the effects' order model, moves in flight", () => {
  it('an undo back to the first move’s order while a second is being sent: noticed at once', async () => {
    const model = new EffectOrderModel(plugin);
    const ids = () => model.items.value.map((i) => i.id);
    const before = ids();
    // the sends' runs finish (the look has each order) but their results are held: both moves are in flight
    let release!: () => void;
    const gate = new Promise<void>((resolve) => (release = resolve));
    const run = plugin.commands.run.bind(plugin.commands);
    const spy = vi.spyOn(plugin.commands, 'run').mockImplementation(async (id, args, options) => {
      const r = await run(id, args, options);
      if (id === 'canvas.set') await gate;
      return r;
    });
    const first = model.move(0, 1);
    await settle();
    const second = model.move(1, 2);
    await settle();
    const afterSecond = ids();
    expect(afterSecond).not.toEqual(before);
    const afterFirst = [before[1], before[0], ...before.slice(2)];
    // the list is the order as moved while the sends are on their way
    expect(plugin.models.canvas.committedLook('main').value.effectOrder).toBeTruthy();
    // the undo takes the look back to the first move's order: the list follows it before the sends settle
    spy.mockImplementation(run);
    expect((await plugin.commands.run('history.undo', {})).ok).toBe(true);
    await settle();
    expect(ids()).toEqual(afterFirst);
    release();
    await Promise.all([first, second]);
    await settle();
    expect(ids()).toEqual(afterFirst);
    await plugin.commands.run('history.undo', {});
    await settle();
    expect(ids()).toEqual(before);
    model.dispose();
  });
});
