// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A selection of any kind in the viewer (viewer › Selection, Stage): the chip and the summary by kind, the sections
// that read atoms greyed with their reason or saying what they use, Clipping and Focus from any part, the level menu's
// groups per kind in the scene. A residue of 1CBS and a CCP4 blob's cells.

import type { StructPlugin, StructResult } from '@molstar/struct-plugin';
import { ccp4Map } from '@molstar/struct-plugin/testing';
import type { MenuItem } from '@molstar/ui/components/context-menu/context-menu';
import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import { DefaultParts } from '../views.js';
import { SelectionBarModel } from '../views/selection/selection-bar.js';
import { SelectionPanelModel } from '../views/selection/selection-model.js';
import { defaultPlugin, fakeFont, load1cbs, mountViewer, nowOf } from './fixture.js';

let plugin: StructPlugin;
let model: SelectionPanelModel;
let map: string;
let repr: string;
const run = (id: string, args: object = {}, options?: { gesture?: string }): Promise<StructResult> =>
  (plugin.commands as unknown as { run(id: string, a: object, o: object): Promise<StructResult> }).run(id, args, {
    origin: 'person',
    ...options,
  });

let realFont: () => void;
beforeAll(async () => {
  realFont = fakeFont();
  plugin = await defaultPlugin();
  await load1cbs(plugin);
  const r = await plugin.api.data.loadVolume({ file: ccp4Map('blob.ccp4') }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  map = r.value!.made.find((m) => m.kind === 'volume')!.ref;
  repr = r.value!.made.find((m) => m.kind === 'volume-representation')!.ref;
  await plugin.settle();
  model = new SelectionPanelModel({ plugin, run });
});
afterAll(async () => {
  await model.dispose();
  await plugin.dispose();
  realFont();
});
afterEach(async () => {
  await plugin.api.selection.clear();
  await plugin.api.selection.setMode({ mode: 'interact' });
  await plugin.settle();
});

const cells = (n: number) => ({ node: map, cells: [[0, n - 1] as const] });
const selectBoth = async () => {
  await plugin.api.selection.set({ target: 'A:12' });
  await plugin.api.selection.add({ part: cells(14) });
  await plugin.settle();
};

describe('the summary and the chip by kind', () => {
  it('a residue and 14 volume cells: the chip names both; the summary a line each', async () => {
    await selectBoth();
    const bar = new SelectionBarModel({ plugin, run: (id, args) => run(id, args) });
    expect(bar.state.value).toMatchObject({
      kind: 'bar',
      label: 'SER 12 A (6 atoms) · 14 volume cells',
    });
    expect(model.summary.value.empty).toBe(false);
    expect(model.summary.value.lines).toEqual([
      expect.stringMatching(/ · SER 12 A \(6 atoms\)$/),
      expect.stringMatching(/ · 14 volume cells$/),
    ]);
    bar.dispose();
  });

  it('cells only: the chip shows them; the hint is gone', async () => {
    await plugin.api.selection.set({ part: cells(3) });
    const bar = new SelectionBarModel({ plugin, run: (id, args) => run(id, args) });
    expect(bar.state.value).toEqual({ kind: 'bar', label: '3 volume cells' });
    expect(model.hint.value).toBeUndefined();
    bar.dispose();
  });
});

describe('the sections filter what they read', () => {
  it('cells only: Color, Show as (its New component too) greyed with their words; Clipping not', async () => {
    await plugin.api.selection.set({ part: cells(14) });
    const why = 'Select atoms first (the selection is 14 volume cells)';
    expect(model.reason.color.value).toBe(why);
    expect(model.reason['show-as'].value).toBe(why);
    model.showAction.set('component');
    expect(model.reason['show-as'].value).toBe(why);
    model.showAction.set('add');
    // Expand to and Around read every part (their levels say why)
    expect(model.needsSelection.value).toBeUndefined();
    expect(model.reason.clipping.value).toBeUndefined();
    // a closed shape: every Cut action can run (a plane has no inside to keep around)
    model.clipping.shape.set('sphere');
    expect(model.clipping.kinds.value.every((k) => !k.disabled)).toBe(true);
    model.clipping.shape.set('plane');
  });

  it('atoms and cells: Color applies and says what it uses', async () => {
    await selectBoth();
    expect(model.reason.color.value).toBeUndefined();
    expect(model.uses.color?.value).toMatch(/^Colors the 1 residue .*; 14 volume cells: not colored$/);
    expect(model.uses.move?.value).toMatch(/; 14 volume cells: not moved$/);
  });

  it('the Color section shows its words in the panel', async () => {
    await selectBoth();
    const m = await mountViewer(plugin);
    await m.viewer.run('view.open', { view: 'selection' });
    await m.viewer.settle();
    const section = m.el.querySelector('[data-section="color"]') as HTMLElement;
    expect(section.querySelector('[data-uses]')?.textContent).toMatch(/14 volume cells: not colored/);
    await m.close();
  });
});

describe('Clipping and Focus from any part', () => {
  it('Around it from the selected cells: a sphere cut through the volume’s representation, one step', async () => {
    await plugin.api.selection.set({ part: cells(5) });
    await model.refresh();
    const steps = plugin.models.history.steps.value.length;
    const r = await model.clipping.add('around', 'sphere');
    expect(r?.ok, r?.message).toBe(true);
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    const cuts = await plugin.api.clipping.list();
    expect(cuts.value?.at(-1)).toMatchObject({ shape: 'sphere', representations: [repr] });
    await run('clipping.clear');
  });

  it('Focus on cells only frames them (no surroundings: those are atoms’)', async () => {
    await plugin.api.selection.set({ part: cells(5) });
    const r = await model.focus();
    expect(r).toMatchObject({ ok: true, message: 'Framed 5 volume cells' });
    expect(plugin.models.focus.current.value).toBeUndefined();
  });
});

describe('the level menu (viewer › Stage)', () => {
  it('a group per kind in the scene, one level kept per kind; choosing one turns Select on', async () => {
    const m = await mountViewer(plugin);
    const part = DefaultParts().find((p) => p.id === 'core.toolbar.mode') as unknown as {
      menu(v: unknown): { value: readonly MenuItem[] };
    };
    const rows = part.menu(m.viewer).value;
    expect(rows.filter((r) => r.heading).map((r) => r.heading)).toEqual(['Structure', 'All instances', 'Volume']);
    expect(rows.filter((r) => r.group === 'volume').map((r) => r.label)).toEqual(['Cell', 'Segment', 'Whole volume']);
    const whole = rows.find((r) => r.id === 'volume:whole-volume')!;
    expect(nowOf(plugin, whole).on).toBe(false);
    nowOf(plugin, whole).run!();
    await m.viewer.settle();
    expect(plugin.models.selection.levels.value).toMatchObject({ volume: 'whole-volume', structure: 'residue' });
    expect(nowOf(plugin, whole).on).toBe(true);
    expect(plugin.models.selection.mode.value).toBe('select');
    await run('selection.set-granularity', { kind: 'volume', level: 'cell' });
    await m.close();
  });
});
