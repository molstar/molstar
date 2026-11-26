/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Selection panel's model over the default plugin and 1CBS, headless (viewer › Selection): the summary and its
// menu, the empty hint by mode, each section's reason and its Apply as the command it runs on the selection.

import { clearFontAtlasCache, setCanvasModule } from '@molstar/graphics/geo/geometry/text/font-atlas';
import { flush } from '@molstar/ui/dom';
import type { StructPlugin, StructResult } from '@molstar/struct-plugin';
import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import { SelectionPanelModel } from '../views/selection/selection-model.js';
import { defaultPlugin, load1cbs } from './fixture.js';

let plugin: StructPlugin;
const runs: { id: string; args: object }[] = [];
const run = (id: string, args: object = {}): Promise<StructResult> => {
  runs.push({ id, args });
  return (plugin.commands as unknown as { run(id: string, a: object, o: object): Promise<StructResult> }).run(
    id,
    args,
    { origin: 'person' },
  );
};
let model: SelectionPanelModel;

/** A font that draws nothing: a measurement's label is made in Node, not looked at (the plugin's tests do the same). */
function fakeFont() {
  const context = {
    measureText: (text: string) => ({ width: 10 * text.length, actualBoundingBoxLeft: 0, actualBoundingBoxRight: 10 }),
    clearRect() {},
    fillText() {},
    getImageData: (_x: number, _y: number, w: number, h: number) => ({ data: new Uint8ClampedArray(w * h * 4) }),
  };
  setCanvasModule({ createCanvas: () => ({ getContext: () => context }) } as never);
}

beforeAll(async () => {
  fakeFont();
  plugin = await defaultPlugin();
  await load1cbs(plugin);
  model = new SelectionPanelModel({ plugin, run });
});
afterAll(async () => {
  model.dispose();
  await plugin.dispose();
  setCanvasModule(undefined);
  clearFontAtlasCache();
});
afterEach(async () => {
  runs.length = 0;
  await plugin.api.selection.clear();
  await plugin.api.selection.setMode({ mode: 'interact' });
});

const reason = (id: keyof SelectionPanelModel['reason']) => model.reason[id].value;

describe('the summary (F-SEL-11)', () => {
  it('empty: the hint by mode; Interact offers Select on the canvas, which switches the mode', async () => {
    expect(model.summary.value.empty).toBe(true);
    expect(model.hint.value).toMatchObject({ selectOnCanvas: true, text: expect.stringContaining('focus now') });
    await model.selectOnCanvas();
    expect(plugin.models.selection.mode.value).toBe('select');
    expect(model.hint.value).toEqual({
      text: 'Click atoms or residues, or type a target (⌘K).',
      selectOnCanvas: false,
    });
  });

  it('selected: the count in Mol* words, a line per structure, no hint', async () => {
    await plugin.api.selection.set({ target: 'A:10-17' });
    flush();
    expect(model.hint.value).toBeUndefined();
    expect(model.summary.value).toMatchObject({ empty: false, label: '8 residues', more: 0 });
    expect(model.summary.value.lines).toEqual([expect.stringMatching(/ · 8 residues$/)]);
  });

  it('its menu: the history, named selections, Invert, Expand, Around; each row its command', async () => {
    await plugin.api.selection.set({ target: 'A:10-17' });
    await plugin.api.selection.set({ target: 'ligand' });
    await plugin.api.selection.saveNamed({ name: 'Retinoic acid' });
    const menu = model.menu();
    expect(menu.map((i) => i.label)).toEqual([
      'Previous selection',
      'History',
      'Named selections',
      'Save as…',
      'Select all',
      'Invert',
      'Expand to',
      'Around',
    ]);
    expect(menu[1].items?.[0].label).toBe('8 residues');
    menu[1].items![0].run();
    await plugin.settle();
    expect(runs.at(-1)).toEqual({ id: 'selection.restore', args: { index: 0 } });
    expect(plugin.models.selection.summary.value.label).toBe('8 residues');
    const named = menu[2].items![0];
    expect(named.label).toBe('Retinoic acid');
    expect(named.items?.map((i) => i.label)).toEqual(['Apply', 'Remove']);
    menu[7].items![0].run();
    expect(runs.at(-1)).toEqual({ id: 'selection.around', args: { radius: 3 } });
    await plugin.settle();
  });

  it('Save as…: the name typed, a commit; empty, it is greyed with the reason', async () => {
    expect(model.menu().find((i) => i.id === 'save')?.disabled).toBe('Select something first');
    await plugin.api.selection.set({ target: 'ligand' });
    model
      .menu()
      .find((i) => i.id === 'save')!
      .run();
    expect(model.saving.value).toBe(model.summary.value.label);
    model.saving.set('Ligand');
    const r = await model.saveAs();
    expect(r?.ok).toBe(true);
    expect(model.saving.value).toBeUndefined();
    expect(plugin.models.selection.named.value.map((n) => n.name)).toContain('Ligand');
  });
});

describe('the sections (F-SEL-11, F-REPR-5, F-MEAS-1, F-SUP-1, F-CLIP-2)', () => {
  it('EC-70: nothing selected, each says what to select; selected, they can run', async () => {
    for (const id of ['color', 'show-as', 'component', 'clipping', 'focus'] as const)
      expect(reason(id)).toBe('Select something first');
    expect(reason('measure')).toBe('A distance needs 2 atoms, 0 picked');
    await plugin.api.selection.set({ target: 'ligand' });
    expect(reason('color')).toBeUndefined();
    expect(reason('show-as')).toBeUndefined();
    expect(reason('focus')).toBeUndefined();
  });

  it('F-REPR-5 Color: `representation.color` on the selection; the layer listed; Reset; Remove', async () => {
    await plugin.api.selection.set({ target: 'ligand' });
    model.color.set(0xe15759);
    const r = await model.applyLayer();
    expect(r.ok, r.message).toBe(true);
    expect(runs.at(-1)).toEqual({ id: 'representation.color', args: { target: 'selection', color: 0xe15759 } });
    expect(model.layers.value).toEqual([expect.objectContaining({ kind: 'color', value: 0xe15759 })]);
    // two color layers read apart: each says where it is
    await plugin.api.selection.set({ target: 'A:10-17' });
    await model.applyLayer();
    const where = model.layers.value
      .filter((l) => l.kind === 'color')
      .map((l) => l.where.split(' ').slice(1).join(' '));
    expect(where).toHaveLength(2);
    expect(where[1]).toBe('A:10-17');
    expect(where[0]).not.toBe(where[1]);
    await model.removeLayer(model.layers.value[1].ref);
    await plugin.api.selection.set({ target: 'ligand' });
    model.layerKind.set('transparency');
    model.amount.set('value', 0.4);
    await model.applyLayer();
    expect(runs.at(-1)).toEqual({
      id: 'representation.add-layer',
      args: { target: 'selection', kind: 'transparency', value: 0.4 },
    });
    await model.resetLayer();
    expect(runs.at(-1)?.args).toMatchObject({ kind: 'transparency', value: 'clear' });
    await model.removeLayer(model.layers.value[0].ref);
    expect(model.layers.value.map((l) => l.kind)).not.toContain('color');
    await model.clearLayers();
    expect(model.layers.value).toEqual([]);
    model.layerKind.set('color');
  });

  it('Show as and Make a component: their commands on the selection, the component then shown as its type', async () => {
    await plugin.api.selection.set({ target: 'ligand' });
    model.showType.set('spacefill');
    expect((await model.showAs()).ok).toBe(true);
    expect(runs.at(-1)).toEqual({ id: 'representation.set', args: { target: 'selection', type: 'spacefill' } });
    model.componentName.set('');
    model.suggestName();
    expect(model.componentName.value).toBe(model.summary.value.label);
    // another target than Show as's (the same target is the component Show as made: the existing one)
    await plugin.api.selection.set({ target: 'A:1-5' });
    model.componentName.set('My ligand');
    model.componentType.set('ball-and-stick');
    const steps = plugin.models.history.steps.value.length;
    const before = (await plugin.api.component.list({})).value?.length ?? 0;
    const made = await model.addComponent();
    expect(made.ok, made.message).toBe(true);
    // one group: the component and its representation, one undo step (v5's "with representation")
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    const listed = await plugin.api.component.list({});
    expect(listed.ok && listed.value?.map((c) => c.label)).toContain('My ligand');
    // one component, shown as the type: its representation's type is the one picked
    expect(listed.value).toHaveLength(before + 1);
    const ref = listed.value!.find((c) => c.label === 'My ligand')!.ref;
    expect(plugin.models.scene.children(ref).value.map((n) => n.label)).toEqual([expect.stringMatching(/ball/i)]);
    model.componentName.set('');
    expect(reason('component')).toBe('Name the component');
  });

  it('v5’s fidelity: a layer on some types only; the measurement options; trace only', async () => {
    await plugin.api.selection.set({ target: 'ligand' });
    model.layerOn.set('representations', ['ball-and-stick']);
    await model.applyLayer();
    expect(runs.at(-1)?.args).toMatchObject({ types: ['ball-and-stick'] });
    model.layerOn.set('representations', []);
    model.measureOptions.set('distanceUnitLabel', 'nm');
    await plugin.settle();
    expect(runs.at(-1)).toEqual({ id: 'measurement.set-options', args: { values: { distanceUnitLabel: 'nm' } } });
    await plugin.api.representation.clearLayers({});
  });

  it('F-MEAS-1 Measure: the atoms picked set the kind; Add makes it; listed; Measure on the canvas is the tool', async () => {
    await plugin.api.selection.set({ target: 'A:1.CA', granularity: 'element' });
    await plugin.api.selection.add({ target: 'A:2.CA', granularity: 'element' });
    expect(model.picked.value).toBe(2);
    expect(model.measureKind.value).toBe('distance');
    expect(reason('measure')).toBeUndefined();
    const r = await model.measure();
    expect(r.ok, r.message).toBe(true);
    await plugin.settle();
    expect(model.measurements.value).toHaveLength(1);
    await model.removeMeasurement(model.measurements.value[0].ref);
    expect(model.measurements.value).toHaveLength(0);
    model.measureKind.set('angle');
    expect(reason('measure')).toBe('A angle needs 3 atoms, 2 picked');
    await model.measureOnCanvas();
    expect(plugin.models.tool.value).toMatchObject({ id: 'measure', args: { kind: 'angle' } });
    await plugin.api.tool.clear();
    model.measureKind.set('distance');
  });

  it('F-CLIP-2 Clipping: clip to the selection, keep it whole in the newest cut; a cut first', async () => {
    await plugin.api.selection.set({ target: 'ligand' });
    model.clipMode.set('keep');
    expect(reason('clipping')).toBe('Add a cut first');
    model.clipMode.set('clip');
    const r = await model.clip();
    expect(r.ok, r.message).toBe(true);
    expect(model.cuts.value).toHaveLength(1);
    model.clipMode.set('keep');
    expect(reason('clipping')).toBeUndefined();
    expect((await model.clip()).ok).toBe(true);
    expect(runs.at(-1)?.id).toBe('clipping.keep-whole');
    await model.removeCut(model.cuts.value[0].ref);
    expect(model.cuts.value).toEqual([]);
    model.clipMode.set('clip');
  });

  it('F-SUP-1 Superpose (EC-93): one structure with a selection is not enough, said; by database counts the loaded', () => {
    expect(reason('superpose')).toBe('Needs 2 structures with a selection, 0 has one');
    model.method.set('by-database');
    expect(reason('superpose')).toBe('Superposing needs 2 structures, 1 loaded');
    model.method.set('by-chains');
  });

  it('Focus and Keep this view', async () => {
    await plugin.api.selection.set({ target: 'ligand' });
    expect((await model.focus()).ok).toBe(true);
    expect(plugin.models.focus.current.value).toBeDefined();
    await model.unfocus();
  });

  it('one section open at a time; a section asked for by the bar opens', () => {
    expect(model.open.value).toBe('color');
    model.show('measure');
    expect(model.open.value).toBe('measure');
    model.show('nonsense');
    expect(model.open.value).toBe('measure');
  });
});
