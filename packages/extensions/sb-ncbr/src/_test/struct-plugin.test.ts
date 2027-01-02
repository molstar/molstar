/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { OrderedSet } from '@molstar/core/data/int';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { hemeCif, testStructPlugin, trackSays } from '@molstar/struct-plugin/testing';
import { sphereCif } from '@molstar/struct-plugin/testing-cifs';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { StateTransformer } from '@molstar/core/state';
import { Task } from '@molstar/core/task';
import { CustomPropertyDescriptor } from '@molstar/model/model/custom-property';
import { CustomModelProperty } from '@molstar/model/props/common/custom-model-property';
import { Bond, StructureElement } from '@molstar/model/model/structure';
import type { LocationColor } from '@molstar/graphics/theme/color';
import { ChargeColors, PartialChargesColorTheme, PartialChargesThemeParams } from '../partial-charges/color.js';
import { ChargeLabel, Engines } from '../struct/charges.js';
import { type ChargeSet, ChargeThemeName, ChargeTrackId, SbNcbr } from '../struct-plugin.js';
import { chargesCif } from './struct-fixtures.js';

// SB NCBR's Struct* plugin part (the package's `_spec`, Plugin part), lazy, on the default spec: a file with two charge
// sets (the SB NCBR pipeline's categories); nothing read.

let plugin: StructPlugin | undefined;
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});

async function setup(cif = chargesCif(), load: object = {}) {
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [SbNcbr],
  });
  const r = await plugin.api.data.loadData({ data: cif, format: 'mmcif', ...load }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  await plugin.settle();
  const structure = plugin.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
  return { p: plugin, structure };
}

const run = (p: StructPlugin, id: string, args: object) =>
  p.commands.run(id as never, args as never, { origin: 'person' } as never) as Promise<{
    ok: boolean;
    message?: string;
    value?: unknown;
  }>;
const state = (p: StructPlugin) => p.extensions.list.value.find((e) => e.id === 'sb-ncbr')?.state;
const steps = (p: StructPlugin) => p.models.history.steps.value.length;

/** The hover line over atom `i` (or its whole residue). */
function line(p: StructPlugin, structure: string, i: number, residue = false) {
  const data = p.models.scene.structureData(structure)!;
  const unit = data.units[0];
  const indices = residue ? OrderedSet.ofRange(0, 2) : OrderedSet.ofSingleton(i);
  const loci = { kind: 'element-loci', structure: data, elements: [{ unit, indices }] };
  return ChargeLabel.line({} as never, { loci: () => loci as never } as never)?.text;
}

/** Atom 0's hover line, its charges read at the first hover. */
async function lineRead(p: StructPlugin, structure: string) {
  line(p, structure, 0);
  await p.settle();
  return line(p, structure, 0);
}

/** The file with a second model, its first atom's charges 0.7 and -0.6. */
function twoModelsCif() {
  const one = chargesCif();
  const atoms = one.split('\n').filter((l) => l.startsWith('ATOM '));
  const second = atoms.map((l, i) => l.replace(/^ATOM \d+/, `ATOM ${i + 6}`).replace(/1$/, '2'));
  const last = atoms[atoms.length - 1];
  const charges = [0.7, -0.6].map((c, i) => `${i + 1} 6 ${c}`);
  return `${one.replace(last, [last, ...second].join('\n'))}${charges.join('\n')}\n`;
}

async function showModel(p: StructPlugin, structure: string, model: number) {
  const r = await run(p, 'structure.set-model', { structure, model });
  expect(r.ok, r.message).toBe(true);
  await p.settle();
}

/** Atom 0's color in the first representation colored by the charges. */
function color(p: StructPlugin, structure: string) {
  const engine = Engines.get(p.models)!;
  const cell = engine.state.data
    .selectQ((q) => q.byRef(structure).subtree())
    .find(
      (c) =>
        (c.transform.params as { colorTheme?: { name?: string } } | undefined)?.colorTheme?.name === ChargeThemeName,
    );
  const repr = (cell?.obj?.data as { repr: { theme: { color: { color(l: unknown, i: boolean): number } } } }).repr;
  const data = p.models.scene.structureData(structure)!;
  const unit = data.units[0];
  return repr.theme.color.color(StructureElement.Location.create(data, unit, unit.elements[0]), false);
}

describe('SB NCBR partial charges (Struct*)', () => {
  it('offers the theme and the preset where the file carries charges, nothing loaded; elsewhere not', async () => {
    const { p, structure } = await setup();
    const offered = (q: StructPlugin, s: string) =>
      q.models.themes.choices({ structures: [s] }).some((t) => t.name === ChargeThemeName);
    expect(offered(p, structure)).toBe(true);
    expect(p.models.presets.appliesNow(structure, 'ext:sb-ncbr-partial-charges')).toBe(true);
    expect(p.models.presets.get('sb-ncbr-partial-charges-preset')?.id).toBe('ext:sb-ncbr-partial-charges');
    expect(state(p)).toBe('stub');
    await p.dispose();
    const { p: q, structure: s } = await setup(hemeCif());
    expect(offered(q, s)).toBe(false);
    expect(q.models.presets.appliesNow(s, 'ext:sb-ncbr-partial-charges')).toMatch(/partial charges/);
    expect((await run(q, 'sb-ncbr.charge-sets', { structure: s })).message).toMatch(/carries no partial charges/);
  });

  it("v5's preset colors by the charges (the part loads), one step; the hover line v5's, read from the file", async () => {
    const { p, structure } = await setup();
    const before = steps(p);
    const r = await run(p, 'structure.apply-preset', { preset: 'ext:sb-ncbr-partial-charges' });
    expect(r.ok, r.message).toBe(true);
    await p.settle();
    expect(state(p)).toBe('loaded');
    expect(steps(p)).toBe(before + 1);
    expect(line(p, structure, 0)).toBe('Atom charge: -0.4000');
    // the residue: its atoms' sum (ALA 1: -0.4 + 0.1 + 0.5)
    expect(line(p, structure, 0, true)).toBe('Residue charge: 0.2000');
  });

  it('atoms without a charge: reported once a theme, not once an atom; a residue one color', async () => {
    const { p, structure } = await setup(
      `${chargesCif().replace(/^1 [23] .*$/gm, (l) => l.replace(/\S+$/, '?'))}\n${sphereCif}`,
    );
    const r = await run(p, 'structure.apply-preset', { preset: 'ext:sb-ncbr-partial-charges' });
    expect(r.ok, r.message).toBe(true);
    await p.settle();
    const data = p.models.scene.structureData(structure)!;
    const warn = vi.spyOn(console, 'warn').mockImplementation(() => {});
    const colors = (chargeType: 'atom' | 'residue') => {
      const values = { ...PD.getDefaultValues(PartialChargesThemeParams), chargeType };
      const theme = PartialChargesColorTheme({ structure: data }, values);
      const color = theme.color as LocationColor;
      const [unit, spheres] = data.units;
      const colors = Array.from(unit.elements, (e) => color(StructureElement.Location.create(data, unit, e), false));
      const index = (i: number) => i as StructureElement.UnitIndex;
      const half = (i: number, j: number) => color(Bond.Location(data, unit, index(i), data, unit, index(j)), false);
      expect([half(0, 3), half(3, 0)]).toEqual([colors[0], colors[3]]);
      const sphere = StructureElement.Location.create(data, spheres, spheres.elements[0]);
      expect(color(sphere, false)).toBe(ChargeColors.MissingCharge);
      return colors;
    };
    const atoms = colors('atom');
    expect(atoms.map((c) => c === ChargeColors.MissingCharge)).toEqual([false, true, true, false, false]);
    expect(warn).toHaveBeenCalledTimes(1);
    const residues = colors('residue');
    expect([new Set(residues.slice(0, 3)).size, new Set(residues.slice(3)).size]).toEqual([1, 1]);
    expect(residues[0]).not.toBe(residues[3]);
    expect(warn).toHaveBeenCalledTimes(1);
  });

  it('the charge track: a residue’s sum in the hover line’s words, another set drawn when it is set', async () => {
    const { p, structure } = await setup();
    const r = await run(p, 'sequence.add-track', { structure, track: ChargeTrackId });
    expect(r.ok, r.message).toBe(true);
    await p.settle();
    expect(`Residue charge: ${trackSays(p, ChargeTrackId, 0)}`).toBe(line(p, structure, 0, true));
    expect(trackSays(p, ChargeTrackId, 0)).toBe('0.2000');
    const root = () => p.models.sequence.current!.spec.root.value;
    const before = root();
    expect((await run(p, 'sb-ncbr.set-charge-set', { structure, set: 2 })).ok).toBe(true);
    await p.settle();
    expect(trackSays(p, ChargeTrackId, 0)).toBe('0.3000');
    expect(root()).not.toBe(before);
  });

  it('the charge track of two models in one structure: drawn again for a set of the second, on one scale', async () => {
    const { p, structure } = await setup(twoModelsCif(), { hierarchy: 'all-models' });
    const second = p.models.scene.roots.value.filter((n) => n.kind === 'structure')[1].id;
    await p.extensions.load('sb-ncbr');
    const state = Engines.get(p.models)!.state.data;
    const up = (ref: string, type: string): string => {
      const t = state.tree.transforms.get(ref)!;
      return t.transformer.definition.name === type ? t.parent : up(t.parent, type);
    };
    const both = state.build().to(up(structure, 'model-from-trajectory'));
    const { ref } = both.apply(StateTransformer.get('ms-plugin.structure-from-trajectory'));
    await both.commit();
    await p.settle();
    expect((await run(p, 'sequence.show', { structure: ref })).ok).toBe(true);
    expect((await run(p, 'sequence.add-track', { structure: ref, track: ChargeTrackId })).ok).toBe(true);
    await p.settle();
    /** The first residue of each model, and the ends of the scales. */
    const drawn = () => {
      const first: number[] = [];
      const scales = new Set<number>();
      const walk = (n: any) => {
        if (String(n.id).startsWith(ChargeTrackId)) {
          if (n.kind === 'values') first.push(+n.params.values[0].toFixed(3));
          if (n.kind === 'layer') scales.add(n.params.domain[1]);
        }
        for (const c of n.children ?? []) walk(c);
      };
      walk(p.models.sequence.current!.spec.root.value);
      return [first, [...scales]];
    };
    expect(drawn()).toEqual([[0.2, 0.7], [0.7]]);
    expect((await run(p, 'sb-ncbr.set-charge-set', { structure: second, set: 2 })).ok).toBe(true);
    await p.settle();
    expect(drawn()).toEqual([[0.2, -0.6], [0.6]]);
  });

  it('lists the charge sets and sets the one read (a step, kept in the state: undone); the line follows', async () => {
    const { p, structure } = await setup();
    const sets = await run(p, 'sb-ncbr.charge-sets', { structure });
    expect(sets.ok, sets.message).toBe(true);
    expect((sets.value as ChargeSet[]).map((s) => [s.id, s.current])).toEqual([
      [1, true],
      [2, false],
    ]);
    const before = steps(p);
    const r = await run(p, 'sb-ncbr.set-charge-set', { structure, set: 2 });
    expect(r.ok, r.message).toBe(true);
    await p.settle();
    expect(steps(p)).toBe(before + 1);
    expect(line(p, structure, 0)).toBe('Atom charge: -0.2000');
    expect((await run(p, 'sb-ncbr.set-charge-set', { structure, set: 2 })).message).toMatch(/already reads/);
    expect((await run(p, 'sb-ncbr.set-charge-set', { structure, set: 7 })).message).toMatch(
      /no charge set 7: give 1, 2/,
    );
    expect((await p.commands.run('history.undo', {})).ok).toBe(true);
    await p.settle();
    // the node's set back: the charges read again at the next hover (spec, The hover line), the line from the one after
    line(p, structure, 0);
    await p.settle();
    expect(line(p, structure, 0)).toBe('Atom charge: -0.4000');
  });

  it('a set stays the one read when another model of the file is shown', async () => {
    const { p, structure } = await setup(twoModelsCif());
    const r = await run(p, 'structure.apply-preset', { preset: 'ext:sb-ncbr-partial-charges' });
    expect(r.ok, r.message).toBe(true);
    expect((await run(p, 'sb-ncbr.set-charge-set', { structure, set: 2 })).ok).toBe(true);
    await p.settle();
    expect(line(p, structure, 0)).toBe('Atom charge: -0.2000');
    const before = color(p, structure);
    await showModel(p, structure, 1);
    expect(line(p, structure, 0)).toBe('Atom charge: -0.6000');
    expect(color(p, structure)).not.toBe(before);
  });

  it('a set undone is undone for every model of the file it was read for', async () => {
    const { p, structure } = await setup(twoModelsCif());
    expect((await run(p, 'structure.apply-preset', { preset: 'ext:sb-ncbr-partial-charges' })).ok).toBe(true);
    expect((await run(p, 'sb-ncbr.set-charge-set', { structure, set: 2 })).ok).toBe(true);
    await showModel(p, structure, 1);
    // the model, then the set
    for (const _ of [0, 1]) expect((await p.commands.run('history.undo', {})).ok).toBe(true);
    await p.settle();
    expect(await lineRead(p, structure)).toBe('Atom charge: -0.4000');
    await showModel(p, structure, 1);
    expect(await lineRead(p, structure)).toBe('Atom charge: 0.7000');
  });

  it.each([
    ['undone', 'history.undo'],
    ['taken away with it', 'structure.remove'],
  ])("a structure's set %s: another structure of the file keeps its own", async (_, command) => {
    const { p, structure: a } = await setup(twoModelsCif(), { hierarchy: 'all-models' });
    const b = p.models.scene.roots.value.filter((n) => n.kind === 'structure')[1].id;
    expect((await run(p, 'structure.apply-preset', { preset: 'ext:sb-ncbr-partial-charges' })).ok).toBe(true);
    expect((await run(p, 'sb-ncbr.set-charge-set', { structure: b, set: 2 })).ok).toBe(true);
    // the first shows the other's model for a while, before and after it has a set of its own
    await showModel(p, a, 1);
    await showModel(p, a, 0);
    expect((await run(p, 'sb-ncbr.set-charge-set', { structure: a, set: 2 })).ok).toBe(true);
    await showModel(p, a, 1);
    await showModel(p, a, 0);
    expect(await lineRead(p, b)).toBe('Atom charge: -0.6000');
    // (an undo: the two models shown, then the set)
    for (const args of command === 'structure.remove' ? [{ structure: a }] : [{}, {}, {}])
      expect((await run(p, command, args)).ok).toBe(true);
    await p.settle();
    expect(await lineRead(p, b)).toBe('Atom charge: -0.6000');
    const sets = (await run(p, 'sb-ncbr.charge-sets', { structure: b })).value as ChargeSet[];
    expect(sets.find((s) => s.current)?.id).toBe(2);
  });

  it('a set undone recolors what is colored by the charges (the properties node a param update)', async () => {
    const { p, structure } = await setup();
    expect((await run(p, 'structure.apply-preset', { preset: 'ext:sb-ncbr-partial-charges' })).ok).toBe(true);
    await p.settle();
    const c1 = color(p, structure);
    expect((await run(p, 'sb-ncbr.set-charge-set', { structure, set: 2 })).ok).toBe(true);
    await p.settle();
    const c2 = color(p, structure);
    expect(c2).not.toBe(c1);
    expect((await p.commands.run('history.undo', {})).ok).toBe(true);
    await p.settle();
    expect(color(p, structure)).toBe(c1);
    expect((await p.commands.run('history.redo', {})).ok).toBe(true);
    await p.settle();
    expect(color(p, structure)).toBe(c2);
  });

  it('a tree without the properties nodes (MVS, an older session): a set inserts the node, recolors; undone, back', async () => {
    plugin = await testStructPlugin({
      features: DefaultStructPluginSpec().features,
      replace: true,
      extensions: [SbNcbr],
    });
    const p = plugin;
    await p.extensions.load('sb-ncbr');
    const engine = Engines.get(p.models)!;
    // the old shape: data, trajectory, model, structure, nothing between
    const data = await engine.builders.data.rawData({ data: twoModelsCif() });
    const trajectory = await engine.builders.structure.parseTrajectory(data, 'mmcif');
    const model = await engine.builders.structure.createModel(trajectory);
    const s = await engine.builders.structure.createStructure(model, { name: 'model', params: {} });
    await p.settle();
    const structure = s.ref;
    expect((await run(p, 'structure.apply-preset', { preset: 'ext:sb-ncbr-partial-charges' })).ok).toBe(true);
    await p.settle();
    const c1 = color(p, structure);
    expect((await run(p, 'sb-ncbr.set-charge-set', { structure, set: 2 })).ok).toBe(true);
    await p.settle();
    // inserted between the model and the structure (the structure's parent now), never beside it
    const tree = engine.state.data.tree;
    const parent = tree.transforms.get(tree.transforms.get(structure).parent);
    expect(parent.transformer.definition.name).toBe('custom-model-properties');
    expect(tree.children.get(model.ref).size).toBe(1);
    const c2 = color(p, structure);
    expect(c2).not.toBe(c1);
    expect((await p.commands.run('history.undo', {})).ok).toBe(true);
    await p.settle();
    expect(color(p, structure)).toBe(c1);
    // taken out while another model is shown: of both
    expect((await p.commands.run('history.redo', {})).ok).toBe(true);
    await showModel(p, structure, 1);
    expect(await lineRead(p, structure)).toBe('Atom charge: -0.6000');
    for (const _ of [0, 1]) expect((await p.commands.run('history.undo', {})).ok).toBe(true);
    await p.settle();
    await showModel(p, structure, 1);
    expect(await lineRead(p, structure)).toBe('Atom charge: 0.7000');
  });

  it('a session saved after a set opens in a fresh plugin reading that set, colored by it', async () => {
    const { p, structure } = await setup();
    expect((await run(p, 'structure.apply-preset', { preset: 'ext:sb-ncbr-partial-charges' })).ok).toBe(true);
    expect((await run(p, 'sb-ncbr.set-charge-set', { structure, set: 2 })).ok).toBe(true);
    await p.settle();
    const c2 = color(p, structure);
    const saved = await p.commands.run('session.save' as never, { form: 'archive' } as never);
    expect(saved.ok, saved.ok ? '' : saved.message).toBe(true);
    const file = (saved as { value: { name: string; bytes: Uint8Array } }).value;
    await p.dispose();
    plugin = await testStructPlugin({
      features: DefaultStructPluginSpec().features,
      replace: true,
      extensions: [SbNcbr],
    });
    const opened = await plugin.commands.run(
      'session.open' as never,
      { file: { name: file.name, bytes: file.bytes }, confirm: true } as never,
    );
    expect(opened.ok, opened.ok ? '' : opened.message).toBe(true);
    await plugin.settle();
    const again = plugin.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
    const sets = await run(plugin, 'sb-ncbr.charge-sets', { structure: again });
    expect((sets.value as ChargeSet[]).find((s) => s.current)?.id).toBe(2);
    expect(color(plugin, again)).toBe(c2);
  });

  it('setting the set leaves every other model property as it is (the node is written with the set only)', async () => {
    const { p, structure } = await setup();
    await p.extensions.load('sb-ncbr');
    const engine = Engines.get(p.models)!;
    const Other = CustomModelProperty.createProvider({
      label: 'Other',
      descriptor: CustomPropertyDescriptor({ name: 'test-other-model-property' }),
      type: 'static',
      defaultParams: { source: PD.Numeric(1) },
      getParams: () => ({ source: PD.Numeric(1) }),
      isApplicable: () => true,
      obtain: async (_ctx, _data, props) => ({ value: `read from ${props.source}` }),
    });
    engine.customModelProperties.register(Other, false);
    try {
      const model = p.models.scene.structureData(structure)!.model;
      await engine.runTask(
        Task.create('Other', (runtime) =>
          Other.attach({ runtime, assetManager: engine.managers.asset }, model, { source: 5 }),
        ),
      );
      expect((await run(p, 'sb-ncbr.set-charge-set', { structure, set: 2 })).ok).toBe(true);
      await p.settle();
      expect(Other.props(model).source).toBe(5);
      expect(Other.get(model).value).toBe('read from 5');
    } finally {
      engine.customModelProperties.unregister('test-other-model-property');
    }
  });
});
