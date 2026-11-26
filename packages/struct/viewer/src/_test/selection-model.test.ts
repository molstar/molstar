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
import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { SelectionPanelModel, SuperposeListed } from '../views/selection/selection-model.js';
import { defaultPlugin, load1cbs } from './fixture.js';

let plugin: StructPlugin;
const runs: { id: string; args: object }[] = [];
const run = (id: string, args: object = {}, options?: { gesture?: string }): Promise<StructResult> => {
  runs.push({ id, args });
  return (plugin.commands as unknown as { run(id: string, a: object, o: object): Promise<StructResult> }).run(
    id,
    args,
    { origin: 'person', ...options },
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
  await model.dispose();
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

  it('its menu: what is kept (the history, named selections, Save as…), then Subtract; each row its command', async () => {
    await plugin.api.selection.set({ target: 'A:10-17' });
    await plugin.api.selection.set({ target: 'ligand' });
    await plugin.api.selection.saveNamed({ name: 'Retinoic acid' });
    const menu = model.menu();
    expect(menu.map((i) => i.label)).toEqual([
      'Previous selection',
      'History',
      'Named selections',
      'Save as…',
      'Subtract from every component',
    ]);
    expect(menu[4].separated).toBe(true);
    expect(menu[1].items?.[0].label).toBe('8 residues');
    menu[1].items![0].run();
    await plugin.settle();
    expect(runs.at(-1)).toEqual({ id: 'selection.restore', args: { index: 0 } });
    expect(plugin.models.selection.summary.value.label).toBe('8 residues');
    const named = menu[2].items!.find((i) => i.label === 'Retinoic acid')!;
    expect(named).toBeDefined();
    expect(named.items?.map((i) => i.label)).toEqual(['Apply', 'Remove']);
    await plugin.settle();
  });

  it('its row: Select all, Invert, Expand to, Around, each its command; the last two need a selection', async () => {
    expect(model.actions().map((i) => [i.label, i.disabled])).toEqual([
      ['Select all', undefined],
      ['Invert', undefined],
      ['Expand to', 'Select something first'],
      ['Around', 'Select something first'],
    ]);
    expect(model.needsSelection.value).toBe('Select something first');
    await plugin.api.selection.set({ target: 'ligand' });
    expect(model.needsSelection.value).toBeUndefined();
    const row = model.actions();
    expect(row.every((i) => i.disabled === undefined)).toBe(true);
    expect(row[2].items?.map((i) => i.label)).toEqual([
      'Whole residues',
      'Whole chains',
      'Whole entities',
      'Whole structures',
    ]);
    row[3].items![0].run();
    expect(runs.at(-1)).toEqual({ id: 'selection.around', args: { radius: 3 } });
    await plugin.settle();
    row[1].run();
    expect(runs.at(-1)).toEqual({ id: 'selection.invert', args: {} });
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
    for (const id of ['color', 'show-as', 'component', 'focus'] as const)
      expect(reason(id)).toBe('Select something first');
    // + Add with nothing selected cuts everything drawn
    expect(reason('clipping')).toBeUndefined();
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
    model.layerOn.value.set('representations', ['ball-and-stick']);
    await model.applyLayer();
    expect(runs.at(-1)?.args).toMatchObject({ types: ['ball-and-stick'] });
    model.layerOn.value.set('representations', []);
    model.measureOptions.set('distanceUnitLabel', 'nm');
    await plugin.settle();
    expect(runs.at(-1)).toEqual({ id: 'measurement.set-options', args: { values: { distanceUnitLabel: 'nm' } } });
    await plugin.api.representation.clearLayers({});
  });

  it('the layer list edits in place through the commands: update with a gesture is one step, move reorders, remove', async () => {
    await plugin.api.selection.set({ target: 'A:10-17' });
    await model.applyLayer();
    await plugin.api.selection.set({ target: 'A:20-25' });
    model.layerKind.set('transparency');
    await model.applyLayer();
    await plugin.api.selection.set({ target: 'A:10-25' });
    await plugin.settle();
    const [color, transparency] = model.layers.value;
    expect([color.kind, transparency.kind]).toEqual(['color', 'transparency']);
    expect(color.group).toBe(transparency.group);
    const steps = plugin.models.history.steps.value.length;
    model.layerList.beginGesture();
    model.layerList.setAmount(transparency.ref, 0.6);
    await plugin.settle();
    model.layerList.setAmount(transparency.ref, 0.8);
    await plugin.settle();
    model.layerList.endGesture();
    expect(runs.filter((r) => r.id === 'representation.update-layer').map((r) => r.args)).toEqual([
      { ref: transparency.ref, value: 0.6 },
      { ref: transparency.ref, value: 0.8 },
    ]);
    expect(model.layers.value[1].value).toBe(0.8);
    model.layerList.move(transparency.ref, 0);
    await plugin.settle();
    expect(runs.at(-1)).toEqual({ id: 'representation.move-layer', args: { ref: transparency.ref, to: 0 } });
    expect(model.layers.value.map((l) => l.ref)).toEqual([transparency.ref, color.ref]);
    // the gesture's two updates and the move: two steps
    expect(plugin.models.history.steps.value.length).toBe(steps + 2);
    model.layerList.remove(color.ref);
    await plugin.settle();
    expect(model.layers.value.map((l) => l.ref)).toEqual([transparency.ref]);
    model.layerKind.set('color');
    await plugin.api.representation.clearLayers({});
  });

  it('Measure’s picks: listed in order with their words, moved and removed by command; residue to residue is a distance', async () => {
    await plugin.api.selection.set({ target: 'A:10', granularity: 'residue' });
    expect(model.measureWhy.value).toBe('A distance needs 2, 1 picked');
    model.measureKind.set('angle');
    expect(model.measureWhy.value).toBe('An angle needs 3, 1 picked');
    await plugin.api.selection.add({ target: 'A:20', granularity: 'residue' });
    await plugin.api.selection.add({ target: 'A:30', granularity: 'residue' });
    expect(model.measureWhy.value).toBeUndefined();
    const words = () => model.pickedParts.value.map((p) => p.label);
    expect(words()).toHaveLength(3);
    expect(words().every((w) => w.startsWith('1CBS '))).toBe(true);
    const [a, b, c] = words();
    await model.movePick(2, 0);
    expect(words()).toEqual([c, a, b]);
    expect(runs.at(-1)).toEqual({ id: 'selection.move-addition', args: { index: 2, to: 0 } });
    // the kind follows the count (3: angle, measuring all three); a distance measures the last two
    expect(model.pickedParts.value.map((p) => p.measured)).toEqual([true, true, true]);
    model.measureKind.set('distance');
    expect(model.pickedParts.value.map((p) => p.measured)).toEqual([false, true, true]);
    const atoms = plugin.models.selection.summary.value.count.atoms;
    await model.removePick(0);
    expect(words()).toEqual([a, b]);
    expect(runs.at(-1)).toEqual({ id: 'selection.remove-addition', args: { index: 0 } });
    expect(plugin.models.selection.summary.value.count.atoms).toBe(atoms);
    model.measureKind.set('distance');
    // two residues, no atoms: the distance between their centers (v5)
    const r = await model.measure();
    expect(r.ok, r.message).toBe(true);
    await plugin.settle();
    expect(model.measurements.value.map((m) => m.label)).toHaveLength(1);
    await model.removeMeasurement(model.measurements.value[0].ref);
  });

  it('a gesture ends when another command runs: two gestures with their own ids are two steps, never merged', async () => {
    await plugin.api.selection.set({ target: 'A:10-17' });
    model.layerKind.set('transparency');
    await model.applyLayer();
    await plugin.settle();
    const [layer] = model.layers.value;
    const steps = plugin.models.history.steps.value.length;
    for (const gesture of ['one', 'two']) {
      await run('representation.update-layer', { ref: layer.ref, value: gesture === 'one' ? 0.2 : 0.7 }, { gesture });
      await run('representation.update-layer', { ref: layer.ref, value: gesture === 'one' ? 0.3 : 0.8 }, { gesture });
    }
    // closed by a command with no gesture
    await run('selection.clear');
    expect(plugin.models.history.steps.value.length).toBe(steps + 2);
    model.layerKind.set('color');
    await plugin.api.representation.clearLayers({});
  });

  it('F-MEAS-1 Measure: the atoms picked set the kind; Add makes it; listed; the tool’s button names the next step', async () => {
    await plugin.api.selection.set({ target: 'A:1.CA', granularity: 'element' });
    await plugin.api.selection.add({ target: 'A:2.CA', granularity: 'element' });
    expect(model.picked.value).toBe(2);
    expect(model.measureKind.value).toBe('distance');
    expect(reason('measure')).toBeUndefined();
    expect(model.measureNext.value).toBe('Pick atoms or parts to measure');
    const r = await model.measure();
    expect(r.ok, r.message).toBe(true);
    await plugin.settle();
    expect(model.measurements.value).toHaveLength(1);
    await model.removeMeasurement(model.measurements.value[0].ref);
    expect(model.measurements.value).toHaveLength(0);
    model.measureKind.set('angle');
    expect(reason('measure')).toBe('A angle needs 3 atoms, 2 picked');
    expect(model.measureNext.value).toBe('Pick 1 more atom');
    model.measureKind.set('dihedral');
    expect(model.measureNext.value).toBe('Pick 2 more atoms');
    model.measureKind.set('angle');
    await model.measureOnCanvas();
    expect(plugin.models.tool.value).toMatchObject({ id: 'measure', args: { kind: 'angle' } });
    await plugin.api.tool.clear();
    model.measureKind.set('distance');
  });

  it('the measure button’s words: nothing picked has no "more"; a residue’s pick is a part (Words)', async () => {
    await plugin.api.selection.clear();
    expect(model.picked.value).toBe(0);
    model.measureKind.set('angle');
    expect(model.measureNext.value).toBe('Pick 3 atoms or parts');
    await plugin.api.selection.set({ target: 'A:1', granularity: 'residue' });
    expect(model.picked.value).toBe(1);
    // the kind follows the count: set it again after each pick
    model.measureKind.set('angle');
    expect(model.measureNext.value).toBe('Pick 2 more parts');
    await plugin.api.selection.add({ target: 'A:2.CA', granularity: 'element' });
    model.measureKind.set('angle');
    expect(model.measureNext.value).toBe('Pick 1 more part');
    await plugin.api.selection.set({ target: 'A:1.CA', granularity: 'element' });
    model.measureKind.set('angle');
    expect(model.measureNext.value).toBe('Pick 2 more atoms');
    await plugin.api.selection.clear();
    model.measureKind.set('distance');
  });

  it('F-CLIP-2 Clipping: + Add through the selection (Through, Keep whole), the active cut, its row and editor', async () => {
    const c = model.clipping;
    await plugin.api.selection.set({ target: 'ligand' });
    await c.refresh();
    expect(c.types.value.length).toBeGreaterThan(0);
    // Through: every type out is nothing to cut
    for (const t of c.types.value) c.toggleType(t);
    expect(reason('clipping')).toBe('Pick a type to cut');
    for (const t of c.types.value) c.toggleType(t);
    expect(reason('clipping')).toBeUndefined();
    c.keepNew.set(true);
    const r = await c.add();
    expect(r.ok, r.message).toBe(true);
    expect(runs.find((x) => x.id === 'clipping.add')?.args).toMatchObject({ target: 'selection', keepWhole: true });
    const cut = c.cuts.value[0];
    expect(cut).toMatchObject({ shape: 'plane', index: 1 });
    expect(cut.kept).toBeGreaterThan(0);
    // the new cut is active: the clip tool on it, its editor made for its shape
    expect(c.active.value).toBe(cut.ref);
    expect(plugin.models.tool.value?.id).toBe('clip');
    expect(c.editor.value).toMatchObject({ cut: cut.ref, shape: 'plane' });
    // the editor: another shape keeps the cut; the form follows; an edit sends only what changed
    await c.shape(cut.ref, 'cube');
    expect(c.cuts.value[0].shape).toBe('cube');
    expect(c.editor.value?.shape).toBe('cube');
    runs.length = 0;
    c.editor.value!.form.setAt('twist', 30);
    await plugin.settle();
    await new Promise((r) => setTimeout(r, 0));
    expect(runs.find((x) => x.id === 'clipping.update')?.args).toEqual({ ref: cut.ref, params: { twist: 30 } });
    await c.refresh();
    expect(c.cuts.value[0].twist).toBeCloseTo(30, 4);
    // the row's flip, drawn in the scene, Settings
    await c.flip(c.cuts.value[0]);
    expect(c.cuts.value[0].invert).toBe(true);
    await c.draw(c.cuts.value[0]);
    expect(c.cuts.value[0].drawn).toBe(true);
    c.settingsForm.setAt('variant', 'instance');
    await new Promise((r) => setTimeout(r, 0));
    await plugin.settle();
    await c.refresh();
    expect(c.settings.value?.variant).toBe('instance');
    c.settingsForm.setAt('variant', 'pixel');
    await new Promise((r) => setTimeout(r, 0));
    await plugin.settle();
    // closing the editor ends the clip tool; remove
    await c.open(cut.ref, false);
    expect(plugin.models.tool.value).toBeUndefined();
    expect(c.editor.value).toBeUndefined();
    await c.remove(cut.ref);
    expect(c.cuts.value).toEqual([]);
    c.keepNew.set(false);
  });

  it('F-CLIP-2 Clipping: a Settings slider dragged is one step; the form holds mid-edit, then follows', async () => {
    const c = model.clipping;
    await c.refresh();
    const steps = plugin.models.history.steps.value.length;
    const tick = async () => {
      await new Promise((r) => setTimeout(r, 0));
      await plugin.settle();
    };
    // a press on the form: its edits one gesture
    c.beginGesture();
    for (const v of [0.2, 0.3, 0.4]) {
      c.settingsForm.setAt('ghostOpacity', v);
      await tick();
    }
    // the same setting changed elsewhere while the press is held: the form keeps what is being edited
    await plugin.api.clipping.settings({ ghostEdgeOpacity: 0.9 });
    await c.refresh();
    expect(c.settingsForm.values.value.ghostEdgeOpacity).toBe(0.5);
    expect(c.settingsForm.values.value.ghostOpacity).toBe(0.4);
    c.endGesture();
    expect(plugin.models.history.steps.value.length).toBe(steps + 2);
    // released: it follows
    await c.refresh();
    expect(c.settingsForm.values.value.ghostEdgeOpacity).toBe(0.9);
    await plugin.api.history.undo();
    await plugin.api.history.undo();
    await c.refresh();
  });

  it('F-CLIP-2 Clipping: nothing selected, + Add cuts everything drawn', async () => {
    const r = await model.clipping.add();
    expect(r.ok, r.message).toBe(true);
    expect(runs.find((x) => x.id === 'clipping.add')?.args).toEqual({ everything: true });
    await plugin.api.tool.clear();
    await plugin.api.clipping.clear();
    await model.clipping.refresh();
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

  it('one section open at a time; a section asked for by the bar opens; `oneOpen` off: each on its own', () => {
    expect(model.open.value).toEqual(['color']);
    model.show('measure');
    expect(model.open.value).toEqual(['measure']);
    model.show('nonsense');
    expect(model.open.value).toEqual(['measure']);
    const many = new SelectionPanelModel({ plugin, run }, { oneOpen: false });
    many.toggle('measure', true);
    expect(many.open.value).toEqual(['color', 'measure']);
    many.toggle('color', false);
    expect(many.open.value).toEqual(['measure']);
    many.dispose();
  });

  it('every registered representation type for a layer’s On (v5’s list), read once', async () => {
    await model.readTypes();
    const options = (model.layerOn.value.params.representations as unknown as { options: [string, string][] }).options;
    // the plugin's registered types (this composition's), not the strip's common five
    const before = ['cartoon', 'ball-and-stick', 'spacefill', 'molecular-surface', 'gaussian-surface'];
    expect(options.map(([v]) => v)).toContain('cartoon');
    expect(options.map(([v]) => v)).not.toEqual(before);
  });

  it('Clear all and Subtract from every component are one step each (v5’s subtract)', async () => {
    await plugin.api.selection.set({ target: 'ligand' });
    await model.applyLayer();
    model.layerKind.set('transparency');
    await model.applyLayer();
    model.layerKind.set('color');
    let steps = plugin.models.history.steps.value.length;
    expect((await model.clearLayers()).ok).toBe(true);
    expect(model.layers.value).toEqual([]);
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    await plugin.api.selection.set({ target: 'A:10-17' });
    steps = plugin.models.history.steps.value.length;
    const r = await model.subtractFromComponents();
    expect(r.ok, r.message).toBe(true);
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
  });

  it('Show as › Replace: `representation.set` with `replace`', async () => {
    await plugin.api.selection.set({ target: 'ligand' });
    model.showMode.set('replace');
    await model.showAs();
    expect(runs.at(-1)?.args).toMatchObject({ replace: true });
    model.showMode.set('add');
  });

  it('EC-93, EC-368: each structure’s row says its part and why; the reference first; most-atoms picks the larger', async () => {
    expect(model.superposeRows.value).toEqual([
      expect.objectContaining({ role: 'out', why: 'nothing selected in it' }),
    ]);
    const cif = readFileSync(resolve(import.meta.dirname, '../../../../../data/examples/1cbs_updated.cif'), 'utf8');
    for (let i = 0; i < 5; i++)
      await plugin.api.data.loadData({ data: cif, format: 'mmcif', copy: true } as never, { origin: 'host' });
    await plugin.settle();
    const all = plugin.models.scene.roots.value.filter((n) => n.kind === 'structure').map((n) => n.id);
    const [, second, third] = all;
    await plugin.api.selection.set({ target: { structures: [second], select: { address: 'A:1-5' } } });
    await plugin.api.selection.add({ target: { structures: [third], select: { address: 'A:1-20' } } });
    const rows = model.superposeRows.value;
    expect(rows.length).toBe(6);
    expect(rows[0]).toMatchObject({ ref: second, role: 'reference', why: '5 residues', label: '1CBS (2)' });
    expect(rows[1]).toMatchObject({ ref: third, role: 'moves', why: '20 residues' });
    expect(rows.filter((r) => r.role === 'out').every((r) => r.why === 'nothing selected in it')).toBe(true);
    expect(SuperposeListed).toBe(5);
    const big = new SelectionPanelModel({ plugin, run }, { superposeReference: 'most-atoms' });
    expect(big.superposeRows.value[0].ref).toBe(third);
    big.dispose();
    model.reference.set(third);
    expect(model.superposeStructures()).toEqual([third, second]);
    model.reference.set(undefined);
    await plugin.api.selection.clear();
    for (const ref of all.slice(1)) await plugin.api.structure.remove({ structure: ref });
  });
});
