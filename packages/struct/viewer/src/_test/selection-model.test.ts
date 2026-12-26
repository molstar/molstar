/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Selection panel's model over the default plugin and 1CBS, headless (viewer › Selection): the summary and its
// menu, the empty hint by mode, each section's reason and its Apply as the command it runs on the selection.

import { flush } from '@molstar/ui/dom';
import type { StructPlugin, StructResult } from '@molstar/struct-plugin';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { ClippingSectionModel } from '../views/selection/clipping-model.js';
import { SelectionPanelModel } from '../views/selection/selection-model.js';
import { SelectionBarModel } from '../views/selection/selection-bar.js';
import { Sel } from '@molstar/struct-plugin/testing';
import { SuperposeListed } from '../views/selection/superpose-model.js';
import { defaultPlugin, fakeFont, load1cbs } from './fixture.js';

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
/** Every run the plugin made (a transaction's sends are the plugin's runs, not the host's). */
const sent: { id: string; args: object }[] = [];

let realFont: () => void;
beforeAll(async () => {
  realFont = fakeFont();
  plugin = await defaultPlugin();
  await load1cbs(plugin);
  model = new SelectionPanelModel({ plugin, run });
  plugin.events.command.subscribe((e) => sent.push({ id: e.id, args: e.args as object }));
});
afterAll(async () => {
  await model.dispose();
  await plugin.dispose();
  realFont();
});
afterEach(async () => {
  runs.length = 0;
  sent.length = 0;
  await plugin.api.selection.clear();
  await plugin.api.selection.setMode({ mode: 'interact' });
});

const reason = (id: keyof SelectionPanelModel['reason']) => model.reason[id].value;
/** A cut made another shape (an agent's `clipping.update`: the view keeps a cut's shape), read back. */
const reshape = async (ref: string, shape: string) => {
  await run('clipping.update', { ref, params: { shape } });
  await model.clipping.refresh();
};

describe('a selection across several structures (EC-72)', () => {
  it('the summary names up to three structures with their counts, "and N more" for the rest', async () => {
    const many = await defaultPlugin();
    const panel = new SelectionPanelModel({
      plugin: many,
      run: (id, args, options) =>
        (many.commands as unknown as { run(id: string, a: object, o: object): Promise<StructResult> }).run(id, args, {
          origin: 'person',
          ...options,
        }),
    });
    try {
      for (let i = 0; i < 5; i++) await load1cbs(many);
      await many.api.selection.set({ target: 'ligand' });
      flush();
      const s = panel.summary.value;
      expect(s.empty).toBe(false);
      expect(s.lines).toHaveLength(3);
      expect(s.more).toBe(2);
      // each line names its structure (two of one name told apart) with its own count
      expect(s.lines[0]).toMatch(/^1CBS · /);
      expect(s.lines[1]).toMatch(/^1CBS \(2\) · /);
      // focusing it from the panel focuses each structure, named as the summary names them
      const focused = await panel.focus();
      expect(focused).toMatchObject({ ok: true, message: 'Focused in 5 structures' });
      expect(many.models.focus.structures.value).toHaveLength(5);
      expect(many.models.focus.current.value?.label).toMatch(/^1CBS: .*; 1CBS \(2\): .* and 2 more structures$/);
    } finally {
      await panel.dispose();
      await many.dispose();
    }
  });
});

describe('the words read only where drawn (plugin › Selection, Words)', () => {
  it('the bar and the panel walk no residue until their words are read; the lines shown only; a name never "+N more"', async () => {
    const many = await defaultPlugin();
    const panel = new SelectionPanelModel(
      {
        plugin: many,
        run: (id, args) =>
          (many.commands as unknown as { run(id: string, a: object, o: object): Promise<StructResult> }).run(id, args, {
            origin: 'person',
          }),
      },
      { summary: { namedStructures: 1 } },
    );
    const bar = new SelectionBarModel({
      plugin: many,
      run: (id, args) => many.commands.run(id as never, args as never),
    });
    const walks = vi.spyOn(Sel.prototype, 'runs');
    try {
      await load1cbs(many);
      await load1cbs(many);
      const [first, second] = many.models.scene.current.value;
      await many.api.selection.set({ target: { structures: [first], select: { address: 'A:10, A:12, A:14, A:16' } } });
      await many.api.selection.add({ target: { structures: [second], select: { address: 'A:20' } } });
      flush();
      walks.mockClear();
      // drawn chrome that needs no words: the bar shown, the panel's state, how many lines
      expect(bar.state.value?.kind).toBe('bar');
      expect(panel.summary.value.empty).toBe(false);
      expect(panel.summary.value.more).toBe(1);
      expect(walks).not.toHaveBeenCalled();
      // the one line shown: its structure's words only
      expect(panel.summary.value.lines).toEqual(['1CBS · A 10, 12, 14 · +1 more range · 4 residues']);
      expect(walks).toHaveBeenCalledTimes(1);
      expect(walks.mock.contexts[0]?.structure).toBe(many.models.scene.structureData(first));
      // a component's default name keeps the ranges, never "+N more"
      await many.api.selection.clear();
      await many.api.selection.set({ target: { structures: [first], select: { address: 'A:10, A:12, A:14, A:16' } } });
      flush();
      expect(panel.componentPlaceholder.value).toBe('1CBS A 10… · 4 residues');
    } finally {
      walks.mockRestore();
      bar.dispose();
      await panel.dispose();
      await many.dispose();
    }
  });
});

describe('the summary (F-SEL-11)', () => {
  it('empty: the hint by mode; Interact offers Select on the canvas, which switches the mode', async () => {
    expect(model.summary.value.empty).toBe(true);
    expect(model.hint.value).toMatchObject({ selectOnCanvas: true, text: expect.stringContaining('focus now') });
    await model.selectOnCanvas();
    expect(plugin.models.selection.mode.value).toBe('select');
    expect(model.hint.value).toEqual({
      text: 'Click to add, click again to remove, Shift+click a range; or type a target (⌘K).',
      selectOnCanvas: false,
    });
  });

  it('selected: the count in Mol* words, a line per structure, no hint', async () => {
    await plugin.api.selection.set({ target: 'A:10-17' });
    flush();
    expect(model.hint.value).toBeUndefined();
    expect(model.summary.value).toMatchObject({ empty: false, label: 'A 10–17 · 8 residues', more: 0 });
    // the count once: the one structure's line names it only
    expect(model.summary.value.lines).toEqual([expect.not.stringMatching(/residues/)]);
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
    expect(menu[1].items?.[0].label).toBe('A 10–17 · 8 residues');
    menu[1].items![0].run();
    await plugin.settle();
    expect(runs.at(-1)).toEqual({ id: 'selection.restore', args: { index: 0 } });
    expect(plugin.models.selection.summary.value.label).toBe('A 10–17 · 8 residues');
    const named = menu[2].items!.find((i) => i.label === 'Retinoic acid')!;
    expect(named).toBeDefined();
    expect(named.items?.map((i) => i.label)).toEqual(['Apply', 'Remove']);
    await plugin.settle();
  });

  it('its row: Select all, Invert, Expand to, Around, each its command; the last two need a selection', async () => {
    expect(model.actions().map((i) => [i.label, i.reason])).toEqual([
      ['Select all', undefined],
      ['Invert', undefined],
      ['Expand to', 'Select something first'],
      ['Around', 'Select something first'],
    ]);
    expect(model.needsSelection.value).toBe('Select something first');
    await plugin.api.selection.set({ target: 'ligand' });
    expect(model.needsSelection.value).toBeUndefined();
    const row = model.actions();
    expect(row.every((i) => i.reason === undefined)).toBe(true);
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
    expect(model.menu().find((i) => i.id === 'save')?.reason).toBe('Select something first');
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
    for (const id of ['color', 'show-as'] as const) expect(reason(id)).toBe('Select something first');
    // Show as's New component: the same reason (one card)
    model.showAction.set('component');
    expect(reason('show-as')).toBe('Select something first');
    model.showAction.set('add');
    // + Add with nothing selected cuts everything drawn
    expect(reason('clipping')).toBeUndefined();
    // Measure has no Apply: each kind its own reason
    expect(reason('measure')).toBeUndefined();
    await plugin.api.selection.set({ target: 'ligand' });
    expect(reason('color')).toBeUndefined();
    expect(reason('show-as')).toBeUndefined();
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

  it('Show as, one card: Add and New component (the old Make a component) on the selection, the component shown as its type', async () => {
    await plugin.api.selection.set({ target: 'ligand' });
    model.showType.set('spacefill');
    expect((await model.showAs()).ok).toBe(true);
    expect(runs.at(-1)).toEqual({ id: 'representation.set', args: { target: 'selection', type: 'spacefill' } });
    // the name: the selection's words as its placeholder, never "Nothing selected"; emptied while edited it stays empty
    model.typeName('x');
    model.typeName('');
    expect(model.componentName.value).toBe('');
    expect(model.componentPlaceholder.value).toBe(SelectionPanelModel.nameOf(model.summary.value));
    expect(model.componentPlaceholder.value).not.toMatch(/Nothing selected/);
    // a name typed does not stick to the next selection's component
    model.typeName('Old name');
    await plugin.api.selection.set({ target: 'A:1-5' });
    expect(model.componentName.value).toBe('');
    model.typeName('My ligand');
    model.showType.set('ball-and-stick');
    model.showAction.set('component');
    const steps = plugin.models.history.steps.value.length;
    const before = (await plugin.api.component.list({})).value?.length ?? 0;
    const made = await model.showAs();
    expect(made.ok, made.message).toBe(true);
    // one group: the component and its representation, one undo step (v5's "with representation")
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    const listed = await plugin.api.component.list({});
    expect(listed.ok && listed.value?.map((c) => c.label)).toContain('My ligand');
    // one component, shown as the type: its representation's type is the one picked
    expect(listed.value).toHaveLength(before + 1);
    const ref = listed.value!.find((c) => c.label === 'My ligand')!.ref;
    expect(plugin.models.scene.children(ref).value.map((n) => n.label)).toEqual([expect.stringMatching(/ball/i)]);
    model.typeName('');
    model.showAction.set('add');
  });

  it('Show as: None is a New component’s; back to Add, the type is a representation again (no silent Ball & Stick)', async () => {
    await plugin.api.selection.set({ target: 'ligand' });
    model.showAction.set('component');
    model.showType.set('none');
    model.showAction.set('replace');
    expect(model.showType.value).toBe('ball-and-stick');
    // a type picked before stays
    model.showType.set('spacefill');
    model.showAction.set('component');
    model.showAction.set('add');
    expect(model.showType.value).toBe('spacefill');
    // an empty name at Apply: the selection's words
    model.showAction.set('component');
    model.showType.set('none');
    model.typeName('');
    const made = await model.showAs();
    expect(made.ok, made.message).toBe(true);
    expect(runs.at(-1)).toEqual({
      id: 'component.add',
      args: { target: 'selection', label: SelectionPanelModel.nameOf(model.summary.value) },
    });
    model.showAction.set('add');
  });

  it('v5’s fidelity: a layer on some types only; the measurement options; trace only', async () => {
    await plugin.api.selection.set({ target: 'ligand' });
    model.layerOn.value.set('representations', ['ball-and-stick']);
    await model.applyLayer();
    expect(runs.at(-1)?.args).toMatchObject({ types: ['ball-and-stick'] });
    model.layerOn.value.set('representations', []);
    model.measure.options.set('distanceUnitLabel', 'nm');
    await plugin.settle();
    expect(runs.at(-1)).toEqual({ id: 'measurement.set-options', args: { values: { distanceUnitLabel: 'nm' } } });
    model.measure.options.set('distanceUnitLabel', '\u212B');
    await plugin.settle();
    await plugin.api.representation.clearLayers({});
  });

  it('the layer list edits in place through the commands: a value’s drag is one step, move reorders, remove', async () => {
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
    const edit = model.layerList.edit(transparency.ref);
    edit.gesture.begin();
    edit.setAmount(0.6);
    await plugin.settle();
    edit.setAmount(0.8);
    await plugin.settle();
    edit.gesture.commit();
    await plugin.commands.transactions.idle();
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

  it('Measure’s points: numbered in order with their names and structure, moved and removed by command', async () => {
    const m = model.measure;
    await plugin.api.selection.set({ target: 'A:10', granularity: 'residue' });
    await plugin.api.selection.add({ target: 'A:20', granularity: 'residue' });
    await plugin.api.selection.add({ target: 'A:30', granularity: 'residue' });
    const names = () => m.picks.value.map((p) => p.name);
    expect(m.picks.value.map((p) => p.structure)).toEqual(['1CBS', '1CBS', '1CBS']);
    const [a, b, c] = names();
    expect(a).toMatch(/^[A-Z]{3} 10 · A$/);
    await m.movePick(2, 0);
    expect(names()).toEqual([c, a, b]);
    const numbers = () => names().map((n) => / (\d+) · /.exec(n)?.[1]);
    expect(numbers()).toEqual(['30', '10', '20']);
    expect(runs.at(-1)).toEqual({ id: 'selection.move-addition', args: { index: 2, to: 0 } });
    const atoms = plugin.models.selection.summary.value.count.atoms;
    await m.removePick(0);
    expect(names()).toEqual([a, b]);
    expect(numbers()).toEqual(['10', '20']);
    expect(m.picks.value.map((x) => x.index)).toEqual([0, 1]);
    expect(runs.at(-1)).toEqual({ id: 'selection.remove-addition', args: { index: 0 } });
    // out of the picks only: what is selected stays
    expect(plugin.models.selection.summary.value.count.atoms).toBe(atoms);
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

  it('F-MEAS-1 Measure: each kind says what it takes, greyed with why; a click adds it (one step), listed with its value', async () => {
    const m = model.measure;
    // none left by another test (a shuffled order)
    await m.refresh();
    for (const x of m.added.value) await m.remove(x.ref);
    const hints = () => m.kinds.value.map((k) => [k.kind, k.hint, k.disabled]);
    expect(hints()).toEqual([
      ['distance', 'needs 2 points', 'needs 2 points, 0 picked'],
      ['angle', 'needs 3 points', 'needs 3 points, 0 picked'],
      ['dihedral', 'needs 4 points', 'needs 4 points, 0 picked'],
      ['label', 'needs a selection', 'Select something first'],
      ['orientation', 'needs a selection', 'Select something first'],
      ['plane', 'needs a selection', 'Select something first'],
    ]);
    // greyed: nothing runs
    expect(await m.add('distance')).toBeUndefined();
    await plugin.api.selection.set({ target: 'A:1.CA', granularity: 'element' });
    await plugin.api.selection.add({ target: 'A:2.CA', granularity: 'element' });
    await plugin.api.selection.add({ target: 'A:3.CA', granularity: 'element' });
    expect(hints()).toEqual([
      ['distance', 'points 2–3', undefined],
      ['angle', 'points 1–3', undefined],
      ['dihedral', 'needs 4 points', 'needs 4 points, 3 picked'],
      ['label', 'of the selection', undefined],
      ['orientation', 'of the selection', undefined],
      ['plane', 'of the selection', undefined],
    ]);
    const steps = plugin.models.history.steps.value.length;
    const r = await m.add('angle');
    expect(r?.ok, r?.message).toBe(true);
    expect(runs.at(-1)).toEqual({ id: 'measurement.add', args: { kind: 'angle' } });
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    expect(m.added.value).toHaveLength(1);
    const [angle] = m.added.value;
    expect(angle.kind).toBe('angle');
    expect(angle.value).toMatch(/°$/);
    expect(angle.points.map((p) => p.name)).toEqual(['CA · PRO 1 · A', 'CA · ASN 2 · A', 'CA · PHE 3 · A']);
    await m.remove(angle.ref);
    expect(m.added.value).toHaveLength(0);
  });

  it('a measurement’s "…": Options, Hide, Focus, Remove; each option edited is one `measurement.set-options { ref }`', async () => {
    const m = model.measure;
    // none left by another test (a shuffled order)
    await m.refresh();
    for (const x of m.added.value) await m.remove(x.ref);
    await plugin.api.selection.set({ target: 'A:1.CA', granularity: 'element' });
    await plugin.api.selection.add({ target: 'A:2.CA', granularity: 'element' });
    await m.add('distance');
    const [d] = m.added.value;
    expect(m.menu(d).map((i) => i.label)).toEqual(['Options', 'Hide', 'Focus', 'Select its points', 'Remove']);
    m.menu(d)[0].run();
    const form = m.editing.value!.form;
    expect(m.editing.value?.ref).toBe(d.ref);
    expect(m.menu(m.added.value[0])[0].label).toBe('Close options');
    const edits: readonly [string, unknown][] = [
      ['customText', 'Salt bridge'],
      ['unitLabel', 'pm'],
      ['textColor', 0xff0000],
      ['textSize', 1.5],
      ['linesColor', 0x0000ff],
      ['linesSize', 0.2],
    ];
    for (const [key, value] of edits) {
      const steps = plugin.models.history.steps.value.length;
      form.set(key as never, value as never);
      await plugin.commands.transactions.idle();
      await plugin.settle();
      await m.refresh();
      expect(runs.filter((x) => x.id === 'measurement.set-options').at(-1)).toEqual({
        id: 'measurement.set-options',
        args: { ref: d.ref, values: { [key]: value } },
      });
      expect(plugin.models.history.steps.value.length).toBe(steps + 1);
      expect((m.added.value[0].style.values as Record<string, unknown>)[key]).toBe(value);
    }
    expect(m.added.value[0].value).toMatch(/ pm$/);
    // a slider's drag: one transaction, one step; the form follows an undo
    const steps = plugin.models.history.steps.value.length;
    form.begin('textSize');
    form.set('textSize' as never, 2 as never);
    await plugin.settle();
    form.set('textSize' as never, 2.5 as never);
    await plugin.settle();
    form.commit('textSize');
    await plugin.commands.transactions.idle();
    expect(plugin.models.history.steps.value.length).toBe(steps + 1);
    await plugin.api.history.undo();
    await m.refresh();
    expect(m.added.value[0].style.values.textSize).toBe(1.5);
    expect((form.values.value as Record<string, unknown>).textSize).toBe(1.5);
    expect(plugin.models.history.steps.value.length).toBeLessThanOrEqual(steps + 1);
    // Hide, then Show
    m.menu(m.added.value[0])[1].run();
    await plugin.settle();
    await m.refresh();
    expect(runs.at(-1)).toEqual({ id: 'measurement.set-visibility', args: { ref: d.ref, visible: false } });
    expect(m.added.value[0].visible).toBe(false);
    expect(m.menu(m.added.value[0])[1].label).toBe('Show');
    // Focus: the camera on its points' atoms
    m.menu(m.added.value[0])[2].run();
    await plugin.settle();
    // its own atoms: the two points' exact bundles, in its one structure
    const own = m.added.value[0];
    const target = {
      structures: [own.points[0].structure],
      select: { combine: 'union', of: own.points.map((x) => x.target.select) },
    };
    expect(runs.at(-1)).toEqual({ id: 'camera.frame', args: { target } });
    expect(own.points.map((x) => x.target.select)).toEqual(d.points.map((x) => x.target.select));
    // Select its points (v5's): the selection set to its atoms
    m.menu(m.added.value[0])[3].run();
    await plugin.settle();
    expect(runs.at(-1)).toEqual({ id: 'selection.set', args: { target, granularity: 'element' } });
    expect(plugin.models.selection.summary.value.count.atoms).toBe(2);
    // Remove: gone, its options closed
    m.menu(m.added.value[0])[4].run();
    await plugin.settle();
    await m.refresh();
    expect(m.added.value).toHaveLength(0);
    expect(m.editing.value).toBeUndefined();
  });

  it('an angle’s and a label’s options are their kind’s', async () => {
    const m = model.measure;
    await m.refresh();
    for (const x of m.added.value) await m.remove(x.ref);
    await plugin.api.selection.set({ target: 'A:1.CA', granularity: 'element' });
    await plugin.api.selection.add({ target: 'A:2.CA', granularity: 'element' });
    await plugin.api.selection.add({ target: 'A:3.CA', granularity: 'element' });
    await m.add('angle');
    await m.add('label');
    const [angle, label] = m.added.value;
    expect(Object.keys(angle.style.params)).toEqual(['customText', 'textColor', 'textSize', 'color', 'linesSize']);
    expect(Object.keys(label.style.params)).toEqual(['customText', 'textColor', 'textSize']);
    m.edit(angle);
    m.editing.value!.form.set('color' as never, 0x00ff00 as never);
    await plugin.settle();
    await m.refresh();
    expect(m.added.value[0].style.values.color).toBe(0x00ff00);
    for (const x of m.added.value) await m.remove(x.ref);
  });

  it('an undo of an add: the list read again, the measurement gone', async () => {
    const m = model.measure;
    await m.refresh();
    for (const x of m.added.value) await m.remove(x.ref);
    await plugin.api.selection.set({ target: 'A:1.CA', granularity: 'element' });
    await plugin.api.selection.add({ target: 'A:2.CA', granularity: 'element' });
    await m.add('distance');
    expect(m.added.value).toHaveLength(1);
    await plugin.api.history.undo();
    await plugin.settle();
    await m.refresh();
    expect(m.added.value).toHaveLength(0);
  });

  it('the Points toggle: the measure tool on at its last kind (pressed), a press again ends it', async () => {
    const m = model.measure;
    expect(m.toolOn.value).toBe(false);
    await m.toggleTool();
    expect(runs.at(-1)).toEqual({ id: 'tool.set', args: { tool: 'measure' } });
    expect(m.toolOn.value).toBe(true);
    await m.toggleTool();
    expect(runs.at(-1)).toEqual({ id: 'tool.clear', args: {} });
    expect(m.toolOn.value).toBe(false);
  });

  it('F-CLIP-2 Clipping: + Add through the selection (Through, Keep whole), the active cut, its row and editor', async () => {
    const c = model.clipping;
    await plugin.api.selection.set({ target: 'ligand' });
    await c.refresh();
    expect(c.types.value.length).toBeGreaterThan(0);
    // Through (New cuts' Representations): every type out (None) is nothing to cut; All back
    const through = c.through.value!;
    through.set('representations', []);
    expect(reason('clipping')).toBe('Pick a type to cut');
    through.set('representations', [...c.types.value]);
    expect(reason('clipping')).toBeUndefined();
    // keep the selection whole is on by default
    expect(c.keepNew.value).toBe(true);
    const r = (await c.add())!;
    expect(r.ok, r.message).toBe(true);
    expect(runs.find((x) => x.id === 'clipping.add')?.args).toMatchObject({ target: 'selection', keepWhole: true });
    const cut = c.cuts.value[0];
    expect(cut).toMatchObject({ shape: 'plane', index: 1 });
    expect(cut.kept).toBeGreaterThan(0);
    // the new cut is active: the clip tool on it, its editor made for its shape
    expect(c.active.value).toBe(cut.ref);
    expect(plugin.models.tool.value?.id).toBe('clip');
    expect(c.editor.value).toMatchObject({ cut: cut.ref, shape: 'plane' });
    // the editor: another shape (an agent's or the API's: the view keeps a cut's shape) keeps the cut; the form
    // follows; an edit sends only what changed
    await reshape(cut.ref, 'cube');
    expect(c.cuts.value[0].shape).toBe('cube');
    expect(c.editor.value?.shape).toBe('cube');
    sent.length = 0;
    c.editor.value!.form.setAt('twist', 30);
    // shown at once, in every reader of the cuts (committed ⊕ pending)
    expect(c.cuts.value[0].twist).toBe(30);
    await plugin.settle();
    await new Promise((r) => setTimeout(r, 0));
    expect(sent.find((x) => x.id === 'clipping.update')?.args).toEqual({ ref: cut.ref, params: { twist: 30 } });
    await c.refresh();
    expect(c.cuts.value[0].twist).toBeCloseTo(30, 4);
    // the row's flip, drawn in the scene, Settings
    const [flipped, drawn] = [c.flipped(cut.ref), c.drawn(cut.ref)];
    flipped.run!();
    expect(c.cuts.value[0].invert).toBe(true);
    await plugin.commands.transactions.idle();
    expect(c.cuts.value[0].invert).toBe(true);
    drawn.run!();
    expect(c.cuts.value[0].drawn).toBe(true);
    await plugin.commands.transactions.idle();
    expect(c.cuts.value[0].drawn).toBe(true);
    // how it is drawn: a row's edit shown at once in the cut, one `clipping.show-cut`
    sent.length = 0;
    c.editor.value!.drawing.setAt('wallOpacity', 0.4);
    expect(c.cuts.value[0].drawing?.wallOpacity).toBe(0.4);
    await plugin.commands.transactions.idle();
    await plugin.settle();
    expect(sent.filter((x) => x.id === 'clipping.show-cut').map((x) => x.args)).toMatchObject([
      { ref: cut.ref, on: true, options: { wallOpacity: 0.4 } },
    ]);
    expect((await plugin.api.clipping.list()).value![0].drawing?.wallOpacity).toBeCloseTo(0.4, 5);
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
  });

  it('F-CLIP-2 Clipping: the kinds through the selection; the one size by number keeps the others in proportion', async () => {
    const c = model.clipping;
    await plugin.api.selection.set({ target: 'ligand' });
    await c.refresh();
    // a plane: around greyed (no inside); a closed shape: every action
    expect(c.kinds.value.map((k) => [k.kind, k.disabled])).toEqual([
      ['middle', undefined],
      ['around', 'needs a closed shape: a plane has no inside'],
      ['draw', undefined],
    ]);
    c.shape.set('sphere');
    expect(c.kinds.value.every((k) => !k.disabled)).toBe(true);
    c.shape.set('plane');
    expect(c.kinds.value[0].hint).toBe(
      'A plane through the selection facing you: the front away, the selection kept whole',
    );
    // New cuts' switch
    c.newCutsForm.setAt('keepWhole', false);
    expect(c.keepNew.value).toBe(false);
    expect(c.kinds.value[0].hint).toBe('A plane through the selection facing you: the front away');
    c.keepNew.set(true);
    expect(c.newCutsForm.values.value.keepWhole).toBe(true);
    // a box through the ligand is its slab: keeping its inside, active, its depth the editor's one size
    await c.add('middle', 'cube');
    expect(runs.find((x) => x.id === 'clipping.add')?.args).toEqual({
      target: 'selection',
      keepWhole: true,
      place: 'slab',
      params: { shape: 'cube' },
    });
    const box = c.cuts.value[0];
    expect(box).toMatchObject({ shape: 'cube', invert: true });
    expect(c.active.value).toBe(box.ref);
    const size = c.editor.value!.size!;
    expect(size.values.value.value).toBeCloseTo(box.scale[1], 1);
    sent.length = 0;
    size.setAt('value', 30);
    await new Promise((r) => setTimeout(r, 0));
    await plugin.settle();
    await new Promise((r) => setTimeout(r, 0));
    expect(sent.find((x) => x.id === 'clipping.update')?.args).toMatchObject({
      ref: box.ref,
      params: { scale: [box.scale[0], 30, box.scale[2]] },
    });
    await c.refresh();
    expect(c.cuts.value[0].scale[1]).toBeCloseTo(30, 4);
    // the shape changed: an ellipsoid's diameter keeps its proportions
    await reshape(box.ref, 'sphere');
    const sphere = c.cuts.value[0];
    c.editor.value!.size!.setAt('value', sphere.scale[0] * 2);
    await new Promise((r) => setTimeout(r, 0));
    await plugin.settle();
    await new Promise((r) => setTimeout(r, 0));
    await c.refresh();
    const now = c.cuts.value[0].scale;
    expect(now[1] / now[0]).toBeCloseTo(sphere.scale[1] / sphere.scale[0], 2);
    // a plane has no size
    await reshape(box.ref, 'plane');
    expect(c.editor.value!.size).toBeUndefined();
    await plugin.api.tool.clear();
    await plugin.api.clipping.clear();
    await c.refresh();
  });

  it('F-CLIP-3 Clipping: the handles live while the section is shown; hidden, the cut stays; Esc ends them for good', async () => {
    const c = model.clipping;
    const ref = (await plugin.api.clipping.add({ everything: true })).value!.ref;
    await c.refresh();
    await c.setShown(true);
    await c.open(ref, true);
    expect(plugin.models.clipping.active.value).toBe(ref);
    // hidden (folded, another tab, the panel closed): the tool ends, the cut stays
    await c.setShown(false);
    expect(plugin.models.tool.value).toBeUndefined();
    expect(plugin.models.clipping.active.value).toBeUndefined();
    expect((await plugin.api.clipping.list()).value!.map((x) => x.ref)).toEqual([ref]);
    // shown again: its handles back
    await c.setShown(true);
    expect(plugin.models.clipping.active.value).toBe(ref);
    // Esc while shown is the person's end: hidden and shown again, none come back
    await plugin.api.tool.escape();
    await c.setShown(false);
    await c.setShown(true);
    expect(plugin.models.tool.value).toBeUndefined();
    // another tool on while hidden is left alone when shown again
    await c.open(ref, true);
    await c.setShown(false);
    await plugin.api.tool.set({ tool: 'measure' });
    await c.setShown(true);
    expect(plugin.models.tool.value?.id).toBe('measure');
    await plugin.api.tool.clear();
    await c.setShown(false);
    await plugin.api.clipping.clear();
    await c.refresh();
  });

  it('F-CLIP-2 Clipping: Keep whole on for a small selection only; around never sends it; the hint says so', async () => {
    const c = model.clipping;
    // a chain: kept whole it would leave the cut nothing to cut
    await plugin.api.selection.set({ target: 'polymer' });
    await c.refresh();
    expect(c.keepNew.value).toBe(false);
    expect(c.kinds.value[0].hint).not.toContain('kept whole');
    await c.add('middle', 'plane');
    expect(runs.find((x) => x.id === 'clipping.add')?.args).not.toHaveProperty('keepWhole');
    await plugin.api.tool.clear();
    await plugin.api.clipping.clear();
    runs.length = 0;
    // a ligand: kept whole, its pocket open
    await plugin.api.selection.set({ target: 'ligand' });
    await c.refresh();
    expect(c.keepNew.value).toBe(true);
    expect(c.kinds.value[0].hint).toContain('the selection kept whole');
    expect(c.kinds.value[1].hint).not.toContain('kept whole');
    await c.add('around', 'sphere');
    expect(runs.find((x) => x.id === 'clipping.add')?.args).toEqual({
      target: 'selection',
      place: 'around',
      params: { shape: 'sphere' },
    });
    await plugin.api.tool.clear();
    await plugin.api.clipping.clear();
    await c.refresh();
  });

  it('F-CLIP-3 Clipping: a show while a hide’s clear is in flight is not lost; a cut removed while hidden never comes back', async () => {
    let release: () => void = () => {};
    let hold = false;
    const host = {
      plugin,
      run: async (id: string, args: object = {}) => {
        if (id === 'tool.clear' && hold) await new Promise<void>((r) => (release = r));
        return run(id, args);
      },
    };
    const c = new ClippingSectionModel(host);
    const ref = (await plugin.api.clipping.add({ everything: true })).value!.ref;
    await c.refresh();
    await c.setShown(true);
    await c.open(ref, true);
    // hidden, its clear held; shown again before the clear resolves
    hold = true;
    const hiding = c.setShown(false);
    const showing = c.setShown(true);
    await new Promise((r) => setTimeout(r, 0));
    hold = false;
    release();
    await hiding;
    await showing;
    expect(c.shown.value).toBe(true);
    expect(plugin.models.clipping.active.value).toBe(ref);
    // hidden, the cut removed elsewhere (an undo, a command); shown again: nothing comes back
    await c.setShown(false);
    await plugin.api.clipping.remove({ ref });
    await c.setShown(true);
    expect(plugin.models.tool.value).toBeUndefined();
    await c.setShown(false);
    await c.dispose();
  });

  it('F-CLIP-2 Clipping: a Settings slider dragged is one step; the form holds mid-edit, then follows', async () => {
    const c = model.clipping;
    await c.refresh();
    const steps = plugin.models.history.steps.value.length;
    const tick = async () => {
      await new Promise((r) => setTimeout(r, 0));
      await plugin.settle();
    };
    // a press on the slider: its edits one transaction, one step
    c.settingsForm.begin('ghostOpacity');
    for (const v of [0.2, 0.3, 0.4]) {
      c.settingsForm.setAt('ghostOpacity', v);
      await tick();
    }
    // another setting changed elsewhere while the press is held: the held row keeps what is being edited, the other follows
    await plugin.api.clipping.settings({ ghostEdgeOpacity: 0.9 });
    await c.refresh();
    expect(c.settingsForm.values.value.ghostEdgeOpacity).toBe(0.9);
    expect(c.settingsForm.values.value.ghostOpacity).toBe(0.4);
    c.settingsForm.commit('ghostOpacity');
    await plugin.commands.transactions.idle();
    await tick();
    expect(plugin.models.history.steps.value.length).toBe(steps + 2);
    // released: it follows
    await c.refresh();
    expect(c.settingsForm.values.value.ghostOpacity).toBeCloseTo(0.4, 5);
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

  it('F-SUP-1 Superpose (EC-93): one structure with a selection is not enough, said; by database counts the loaded', async () => {
    const sup = await model.superposeSection();
    // one structure loaded: no method can run, said for the one in effect
    expect(reason('superpose')).toBe('Superposing needs 2 structures, 1 loaded');
    sup.method.set('by-database');
    flush();
    expect(reason('superpose')).toBe('Superposing needs 2 structures, 1 loaded');
    sup.method.set('by-chains');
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

  it('Clipping’s representations field: New cuts’ types by the registry’s names, one form while they stay; Cuts through one transaction, judged at close', async () => {
    const c = model.clipping;
    await plugin.api.selection.set({ target: 'ligand' });
    await c.refresh();
    // the selection's types, by their names (never the ids), every one picked
    const through = c.through.value!;
    const options = (through.params.representations as unknown as { options: [string, string][] }).options;
    expect(options).toContainEqual(['ball-and-stick', 'Ball & Stick']);
    expect(options).toContainEqual(['cartoon', 'Cartoon']);
    expect(through.values.value.representations).toEqual(c.types.value);
    // one type out: new cuts go through the others; the form is kept by a read (an open checklist stays open)
    through.set('representations', ['ball-and-stick']);
    expect(c.chosen.value).toEqual(['ball-and-stick']);
    await c.refresh();
    expect(c.through.value).toBe(through);
    runs.length = 0;
    const added = (await c.add())!;
    expect(added.ok, added.message).toBe(true);
    expect(runs.find((x) => x.id === 'clipping.add')?.args).toMatchObject({ types: ['ball-and-stick'] });
    // the cut's own field: what it cuts through, by the representations' names; one off and on again, each applied
    const cut = c.cuts.value[0];
    const cutsThrough = c.cutsThrough.value!;
    expect(cutsThrough.values.value.representations).toEqual(cut.representations);
    const names = (cutsThrough.params.representations as unknown as { options: [string, string][] }).options;
    expect(names.find(([r]) => r === cut.representations[0])?.[1]).toMatch(/^Ball & Stick/);
    const all = names.map(([r]) => r);
    const steps = () => plugin.models.history.steps.value.length;
    const cutReps = () => [...c.cuts.value[0].representations].sort();
    // the checklist is one transaction from open to close: every one picked, toggles mid-choice, one step at close
    const field = () => c.cutsThrough.value!;
    const before = steps();
    sent.length = 0;
    field().begin('representations');
    field().set('representations', all);
    field().set(
      'representations',
      all.filter((r) => r !== all[0]),
    );
    field().set('representations', all);
    expect(sent.filter((x) => x.id === 'clipping.update')).toEqual([]);
    field().commit('representations');
    await plugin.commands.transactions.idle();
    await plugin.settle();
    expect(cutReps()).toEqual([...all].sort());
    expect(sent.filter((x) => x.id === 'clipping.update').map((x) => x.args)).toEqual([
      { ref: cut.ref, params: { representations: all } },
    ]);
    expect(steps()).toBe(before + 1);
    // None mid-choice is shown, and refused at close with its reason (a cut keeps one, EC-97): no step, put back
    field().begin('representations');
    field().set('representations', []);
    expect(field().values.value.representations).toEqual([]);
    field().commit('representations');
    await plugin.commands.transactions.idle();
    await plugin.settle();
    expect(field().error('representations').value).toBe('That is all the cut is on: remove the cut instead');
    expect([...field().values.value.representations].sort()).toEqual([...all].sort());
    expect(cutReps()).toEqual([...all].sort());
    expect(steps()).toBe(before + 1);
    await c.remove(cut.ref);
    through.set('representations', [...c.types.value]);
    await c.refresh();
  });

  it('Color’s representations: none picked reads All representations; every one picked sends none (a type added later too)', async () => {
    await plugin.api.selection.set({ target: 'ligand' });
    const form = model.layerOn.value;
    expect((form.params.representations as unknown as { emptyValue: string }).emptyValue).toBe('All representations');
    const every = (form.params.representations as unknown as { options: [string, string][] }).options.map(([t]) => t);
    form.set('representations', every);
    runs.length = 0;
    await model.applyLayer();
    expect(runs.at(-1)?.args).not.toHaveProperty('types');
    form.set('representations', []);
    await plugin.api.representation.clearLayers({});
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
    model.showAction.set('replace');
    await model.showAs();
    expect(runs.at(-1)?.args).toMatchObject({ replace: true });
    model.showAction.set('add');
  });

  it('EC-93, EC-368: each structure’s row says its part and why; the reference first; most-atoms picks the larger', async () => {
    const sup = await model.superposeSection();
    expect(sup.rows.value).toEqual([expect.objectContaining({ role: 'out', why: 'nothing selected in it' })]);
    const cif = readFileSync(resolve(import.meta.dirname, '../../../../../data/examples/1cbs_updated.cif'), 'utf8');
    for (let i = 0; i < 5; i++)
      await plugin.api.data.loadData({ data: cif, format: 'mmcif', copy: true } as never, { origin: 'host' });
    await plugin.settle();
    const all = plugin.models.scene.roots.value.filter((n) => n.kind === 'structure').map((n) => n.id);
    const [, second, third] = all;
    await plugin.api.selection.set({ target: { structures: [second], select: { address: 'A:1-5' } } });
    await plugin.api.selection.add({ target: { structures: [third], select: { address: 'A:1-20' } } });
    const rows = sup.rows.value;
    expect(rows.length).toBe(6);
    expect(rows[0]).toMatchObject({ ref: second, role: 'reference', why: 'A 1–5 · 5 residues', label: '1CBS (2)' });
    expect(rows[1]).toMatchObject({ ref: third, role: 'moves', why: 'A 1–20 · 20 residues' });
    expect(rows.filter((r) => r.role === 'out').every((r) => r.why === 'nothing selected in it')).toBe(true);
    expect(SuperposeListed).toBe(5);
    const big = new SelectionPanelModel({ plugin, run }, { superposeReference: 'most-atoms' });
    expect((await big.superposeSection()).rows.value[0].ref).toBe(third);
    await big.dispose();
    sup.reference.set(third);
    expect(sup.structures()).toEqual([third, second]);
    sup.reference.set(undefined);
    await plugin.api.selection.clear();
    for (const ref of all.slice(1)) await plugin.api.structure.remove({ structure: ref });
  });
});
