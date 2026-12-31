/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { OrderedSet } from '@molstar/core/data/int';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { hemeCif, testStructPlugin, trackSays } from '@molstar/struct-plugin/testing';
import { Task } from '@molstar/core/task';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { StateTransformer } from '@molstar/core/state';
import { afterEach, describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CustomPropertyDescriptor } from '@molstar/model/model/custom-property';
import { CustomStructureProperty } from '@molstar/model/props/common/custom-structure-property';
import { Engines } from '../struct/engine.js';
import {
  Anvil,
  type MembraneInfo,
  MembraneKind,
  type MembraneModel,
  type MembraneRow,
  MembraneTrackId,
} from '../struct-plugin.js';

// ANVIL's Struct* plugin part (the package's `_spec`, Plugin part), lazy, on the default spec: crambin (1CRN, one
// chain of 46 residues) is what ANVIL places a membrane around; computed locally, nothing read.

let plugin: StructPlugin | undefined;
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});

async function setup(load: { url: string } | { data: string; format: string } = { url: 'fixture:1crn.cif' }) {
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [Anvil],
    fixtures: ['1crn.cif'],
  });
  const r = await ('url' in load
    ? plugin.api.data.loadUrl({ url: load.url }, { origin: 'host' })
    : plugin.api.data.loadData(load as never, { origin: 'host' }));
  if (!r.ok) throw new Error(r.message);
  await plugin.settle();
  const structure = plugin.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
  return { plugin, structure };
}

const run = (p: StructPlugin, id: string, args: object) =>
  p.commands.run(id as never, args as never, { origin: 'person' } as never) as Promise<{
    ok: boolean;
    message?: string;
    value?: unknown;
  }>;

const model = (p: StructPlugin) => (p.models.ext.anvil as { membrane: MembraneModel } | undefined)?.membrane;
const row = (p: StructPlugin, s: string): MembraneRow => model(p)!.row(s).value;
const steps = (p: StructPlugin) => p.models.history.steps.value.length;
const state = (p: StructPlugin) => p.extensions.list.value.find((e) => e.id === 'anvil')?.state;

describe('ANVIL (Struct* plugin part)', () => {
  it('is lazy: its commands and preset listed from the stub, loaded by the first run', async () => {
    const { plugin: p, structure } = await setup();
    expect(state(p)).toBe('stub');
    expect(p.commands.get('anvil.show')).toBeDefined();
    expect(model(p)).toBeUndefined();
    // the preset offered by the facts (a protein chain of 15 residues or more), nothing loaded
    expect(p.models.presets.appliesNow(structure, 'ext:anvil-membrane')).toBe(true);
    expect(p.models.presets.get('preset-membrane-orientation')?.id).toBe('ext:anvil-membrane');
    expect(state(p)).toBe('stub');
    expect((await run(p, 'anvil.info', { structure })).ok).toBe(true);
    expect(state(p)).toBe('loaded');
  });

  it('shows the membrane as one step (computed locally), its row the thickness; again: nothing; hidden; undone', async () => {
    const { plugin: p, structure } = await setup();
    await p.extensions.load('anvil');
    expect(row(p, structure)).toMatchObject({ applies: true, shown: false });
    expect(row(p, structure).thickness).toBeUndefined();
    const before = steps(p);
    const r = await run(p, 'anvil.show', { structure });
    expect(r.ok, r.message).toBe(true);
    await p.settle();
    expect(steps(p)).toBe(before + 1);
    const shown = row(p, structure);
    expect(shown).toMatchObject({ shown: true, look: { planes: true, rims: true, dashed: false, opacity: 0.5 } });
    expect(shown.thickness).toBeGreaterThan(10);
    // idempotent: shown already, no second membrane, no step
    expect((await run(p, 'anvil.show', { structure })).ok).toBe(true);
    expect(steps(p)).toBe(before + 1);
    // its node under the structure's Other group, not a root shape
    const other = p.models.scene.children(structure, 'other').value;
    expect(other.filter((n) => n.kind === MembraneKind)).toHaveLength(1);
    expect(p.models.scene.roots.value.filter((n) => n.kind === 'shape')).toEqual([]);
    // shown beside the structure: the camera stays (graphics canvas.md, `addition`)
    const node = shown.node!;
    const drawn = () => Engines.get(p.models)!.engine.state.data.cells.get(node);
    expect((drawn()!.obj!.data as { repr: { state: object } }).repr.state).toMatchObject({ addition: true });
    expect((await run(p, 'anvil.look', { structure, opacity: 0.2 })).ok).toBe(true);
    // the eye's off: a step, the membrane kept with its look
    expect((await run(p, 'anvil.show', { structure, visible: false })).ok).toBe(true);
    await p.settle();
    expect(row(p, structure)).toMatchObject({ shown: false, node, look: { opacity: 0.2 } });
    expect(steps(p)).toBe(before + 3);
    expect((await p.commands.run('history.undo', {})).ok).toBe(true);
    await p.settle();
    expect(row(p, structure).shown).toBe(true);
    // Remove takes it away
    expect((await run(p, 'anvil.remove', { structure })).ok).toBe(true);
    await p.settle();
    expect(row(p, structure)).toMatchObject({ shown: false });
    expect(row(p, structure).node).toBeUndefined();
  });

  it('computes beside the lane, no step; stopped by its signal it leaves nothing', async () => {
    const { plugin: p, structure } = await setup();
    await p.extensions.load('anvil');
    const before = steps(p);
    const stop = new AbortController();
    const going = p.commands.run('anvil.compute' as never, { structure } as never, { signal: stop.signal } as never);
    stop.abort();
    expect(((await going) as { ok: boolean }).ok).toBe(false);
    expect([row(p, structure).shown, steps(p)]).toEqual([false, before]);
    expect((await run(p, 'anvil.compute', { structure })).ok).toBe(true);
    expect(row(p, structure).thickness).toBeGreaterThan(10);
    expect([row(p, structure).shown, steps(p)]).toEqual([false, before]);
  });

  it('a row read before a compute has the thickness after it (no engine update tells it)', async () => {
    const { plugin: p, structure } = await setup();
    await p.extensions.load('anvil');
    expect(row(p, structure).thickness).toBeUndefined();
    expect((await run(p, 'anvil.compute', { structure })).ok).toBe(true);
    expect(row(p, structure).thickness).toBeGreaterThan(10);
  });

  it("looks as asked (v5's params), one step a change; neither planes nor rims refused", async () => {
    const { plugin: p, structure } = await setup();
    expect((await run(p, 'anvil.show', { structure })).ok).toBe(true);
    await p.settle();
    expect((await run(p, 'anvil.look', { structure, rims: false, dashed: true, opacity: 0.2 })).ok).toBe(true);
    await p.settle();
    expect(row(p, structure).look).toEqual({ planes: true, rims: false, dashed: true, opacity: 0.2 });
    const r = await run(p, 'anvil.look', { structure, planes: false });
    expect(r.ok).toBe(false);
    expect(r.message).toMatch(/neither planes nor rims/);
  });

  it('fits with new settings (kept in the state, so undone), describes it, selects the residues in it', async () => {
    const { plugin: p, structure } = await setup();
    expect((await run(p, 'anvil.show', { structure })).ok).toBe(true);
    await p.settle();
    expect(row(p, structure).settings.minThickness).toBe(20);
    const r = await run(p, 'anvil.fit', { structure, minThickness: 25, adjust: 0 });
    expect(r.ok, r.message).toBe(true);
    await p.settle();
    expect(row(p, structure)).toMatchObject({ shown: true, settings: { minThickness: 25, adjust: 0 } });
    const info = await run(p, 'anvil.info', { structure });
    expect(info.ok, info.message).toBe(true);
    const value = info.value as MembraneInfo;
    expect(value.settings).toMatchObject({ minThickness: 25, adjust: 0 });
    expect(value.embeddedResidues).toBeGreaterThan(0);
    expect(Math.hypot(...value.normal)).toBeCloseTo(1, 2);
    const sel = await run(p, 'anvil.select-embedded', { structure });
    expect(sel.ok, sel.message).toBe(true);
    expect((await p.commands.run('history.undo', {})).ok).toBe(true);
    await p.settle();
    expect(row(p, structure).settings.minThickness).toBe(20);
  });

  it('the first fit undone: the membrane placed with the defaults again (the properties node a param update)', async () => {
    const { plugin: p, structure } = await setup();
    expect((await run(p, 'anvil.show', { structure })).ok).toBe(true);
    await p.settle();
    const t0 = row(p, structure).thickness!;
    expect((await run(p, 'anvil.fit', { structure, minThickness: 30, maxThickness: 40, adjust: 0 })).ok).toBe(true);
    await p.settle();
    const t1 = row(p, structure).thickness!;
    expect(t1).not.toBe(t0);
    expect((await p.commands.run('history.undo', {})).ok).toBe(true);
    await p.settle();
    // the membrane computed again with the defaults: its row, its info
    expect(row(p, structure)).toMatchObject({ shown: true, thickness: t0, settings: { minThickness: 20 } });
    const info = (await run(p, 'anvil.info', { structure })).value as MembraneInfo;
    expect(info.settings.minThickness).toBe(20);
    expect(info.thickness).toBe(t0);
    // the defaults fitted: the membrane is the defaults'
    expect((await run(p, 'anvil.fit', { structure })).ok).toBe(true);
    await p.settle();
    expect(row(p, structure).thickness).toBe(t0);
  });

  it('a moved structure (its conformation transform first): one properties node, the membrane on the moved atoms', async () => {
    const { plugin: p, structure } = await setup();
    await p.extensions.load('anvil');
    const engine = Engines.get(p.models)!.engine;
    // as a superposition or a move makes it: structure, conformation transform, properties node
    const shift = Mat4.fromTranslation(Mat4(), Vec3.create(100, 0, 0));
    await engine
      .build()
      .to(structure)
      .insert(
        StateTransformer.get('ms-plugin.transform-structure-conformation') as never,
        {
          transform: { name: 'matrix', params: { data: shift, transpose: false } },
        } as never,
      )
      .commit();
    await p.settle();
    const nodes = () =>
      engine.state.data.selectQ((q: any) =>
        q
          .byRef(structure)
          .subtree()
          .filter((c: any) => c.transform.transformer.id === 'ms-plugin.custom-structure-properties'),
      ).length;
    expect(nodes()).toBe(1);
    const before = steps(p);
    expect((await run(p, 'anvil.fit', { structure, minThickness: 30, maxThickness: 40, adjust: 0 })).ok).toBe(true);
    await p.settle();
    expect(nodes()).toBe(1);
    const info = (await run(p, 'anvil.info', { structure })).value as MembraneInfo;
    // the membrane is placed around the moved atoms (1CRN's center is near the origin: moved by 100 Å in x)
    expect(info.center[0]).toBeGreaterThan(80);
    expect(info.settings.minThickness).toBe(30);
    expect(steps(p)).toBe(before + 1);
    expect((await p.commands.run('history.undo', {})).ok).toBe(true);
    await p.settle();
    expect(nodes()).toBe(1);
    // nothing disposed: the structure still reads; the fit (which showed it) taken back, the defaults again
    expect(row(p, structure)).toMatchObject({ applies: true, shown: false, settings: { minThickness: 20 } });
    expect(((await run(p, 'anvil.info', { structure })).value as MembraneInfo).center[0]).toBeGreaterThan(80);
  });

  it('the membrane track: offered while the membrane is shown, its residues the selection’s, moved or not', async () => {
    const { plugin: p, structure } = await setup();
    const offered = () => p.models.sequence.tracksOf(structure).value.some((t) => t.id === MembraneTrackId);
    expect(offered()).toBe(false);
    expect((await run(p, 'sequence.add-track', { structure, track: MembraneTrackId })).message).toMatch(
      /membrane first/,
    );
    expect((await run(p, 'anvil.show', { structure })).ok).toBe(true);
    await p.settle();
    expect(offered()).toBe(true);
    expect((await run(p, 'sequence.add-track', { structure, track: MembraneTrackId })).ok).toBe(true);
    await p.settle();
    /** The positions the band draws in the membrane (one chain). */
    const drawn = () => {
      const out: number[] = [];
      const walk = (n: any) => {
        if (n.kind === 'ranges' && String(n.id).startsWith(MembraneTrackId))
          for (let i = 0; i < n.params.rows.start.length; i++)
            for (let k = n.params.rows.start[i]; k < n.params.rows.end[i]; k++) out.push(k);
        for (const c of n.children ?? []) walk(c);
      };
      walk(p.models.sequence.current!.spec.root.value);
      return out;
    };
    const embedded = async () => ((await run(p, 'anvil.info', { structure })).value as MembraneInfo).embeddedResidues;
    const still = drawn();
    expect(still.length).toBeGreaterThan(0);
    expect(still).toHaveLength(await embedded());
    expect(trackSays(p, MembraneTrackId, still[0], { item: true })).toBe('In the membrane');
    // hidden: nothing drawn, the track kept in the band; shown: drawn again
    await run(p, 'anvil.hide', { structure });
    await p.settle();
    expect(drawn()).toEqual([]);
    await run(p, 'anvil.show', { structure });
    await p.settle();
    expect(drawn()).toEqual(still);
    const shift = [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 100, 0, 0, 1];
    const moved = await run(p, 'structure.transform', { structure, matrix: shift });
    expect(moved.ok, moved.message).toBe(true);
    await p.settle();
    expect(drawn()).toEqual(still);
    expect(await embedded()).toBe(still.length);
  });

  it('the membrane track on an assembly’s copies: each copy’s residues are the ones the selection has', async () => {
    // 1CRN twice, its second copy turned (x, z, -y) and moved, so that the two are in the membrane differently
    const text = readFileSync(new URL('../../../../../data/examples/1crn.cif', import.meta.url), 'utf8');
    const names = ['id', 'type', 'name', 'symmetry_operation'];
    for (const i of [1, 2, 3]) names.push(...[1, 2, 3].map((j) => `matrix[${i}][${j}]`), `vector[${i}]`);
    const op = (id: number, turn: string) => `${id} 'point symmetry operation' ${id}_555 ? ${turn}`;
    const operators = `loop_\n${names.map((n) => `_pdbx_struct_oper_list.${n}`).join('\n')}\n${op(1, '1 0 0 0 0 1 0 0 0 0 1 0')}\n${op(2, '1 0 0 0 0 0 1 30 0 -1 0 10')}\n`;
    const cif = text
      .replace(/(_pdbx_struct_assembly_gen\.oper_expression\s+)1/, "$1'1,2'")
      .replace(/(_pdbx_struct_oper_list\..*\n)+/, () => operators);
    const { plugin: p, structure } = await setup({ data: cif, format: 'mmcif' });
    expect((await run(p, 'anvil.show', { structure })).ok).toBe(true);
    expect((await run(p, 'sequence.add-track', { structure, track: MembraneTrackId })).ok).toBe(true);
    await p.settle();
    const drawn: Record<string, number[]> = {};
    const walk = (n: any) => {
      if (n.kind === 'ranges' && String(n.id).startsWith(MembraneTrackId))
        for (let i = 0; i < n.params.rows.start.length; i++)
          for (let k = n.params.rows.start[i]; k < n.params.rows.end[i]; k++) (drawn[n.id.slice(-2)] ??= []).push(k);
      for (const c of n.children ?? []) walk(c);
    };
    walk(p.models.sequence.current!.spec.root.value);
    expect((await run(p, 'anvil.select-embedded', { structure })).ok).toBe(true);
    const loci = p.targets.resolveLoci('selection').loci.get(structure)!;
    const units = p.models.scene.structureData(structure)!.units;
    const selected: Record<string, number[]> = {};
    for (const { unit, indices } of loci.elements) {
      const { residueAtomSegments, residues } = (unit as any).model.atomicHierarchy;
      const at = new Set<number>();
      OrderedSet.forEach(indices, (i) =>
        at.add(residues.label_seq_id.value(residueAtomSegments.index[unit.elements[i]]) - 1),
      );
      selected[`u${units.indexOf(unit)}`] = [...at];
    }
    expect(Object.keys(selected)).toEqual(['u0', 'u1']);
    expect(selected.u0).not.toEqual(selected.u1);
    expect(drawn).toEqual(selected);
  });

  it('a session saved after a fit opens in a fresh plugin with the fit (the properties node carries it)', async () => {
    const { plugin: p, structure } = await setup();
    expect((await run(p, 'anvil.fit', { structure, minThickness: 30, maxThickness: 40, adjust: 0 })).ok).toBe(true);
    await p.settle();
    const fitted = row(p, structure).thickness;
    const saved = await p.commands.run('session.save' as never, { form: 'archive' } as never);
    expect(saved.ok, saved.ok ? '' : saved.message).toBe(true);
    const file = (saved as { value: { name: string; bytes: Uint8Array } }).value;
    await p.dispose();
    plugin = await testStructPlugin({
      features: DefaultStructPluginSpec().features,
      replace: true,
      extensions: [Anvil],
      fixtures: ['1crn.cif'],
    });
    const opened = await plugin.commands.run(
      'session.open' as never,
      { file: { name: file.name, bytes: file.bytes }, confirm: true } as never,
    );
    expect(opened.ok, opened.ok ? '' : opened.message).toBe(true);
    await plugin.settle();
    const again = plugin.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
    expect(row(plugin, again)).toMatchObject({ shown: true, thickness: fitted, settings: { minThickness: 30 } });
  });

  it("fitting leaves every other structure property as it is (the node is written with ANVIL's settings only)", async () => {
    const { plugin: p, structure } = await setup();
    await p.extensions.load('anvil');
    const engine = Engines.get(p.models)!.engine;
    // another property, read with params not its defaults (a report read for a given source)
    const Other = CustomStructureProperty.createProvider({
      label: 'Other',
      descriptor: CustomPropertyDescriptor({ name: 'test-other-property' }),
      type: 'root',
      defaultParams: { source: PD.Numeric(1) },
      getParams: () => ({ source: PD.Numeric(1) }),
      isApplicable: () => true,
      obtain: async (_ctx, _data, props) => ({ value: `read from ${props.source}` }),
    });
    engine.customStructureProperties.register(Other, false);
    try {
      const s = p.models.scene.structureData(structure)!;
      await engine.runTask(
        Task.create('Other', (runtime) =>
          Other.attach({ runtime, assetManager: engine.managers.asset }, s, { source: 5 }),
        ),
      );
      expect((await run(p, 'anvil.fit', { structure, adjust: 0 })).ok).toBe(true);
      await p.settle();
      expect(Other.props(s.root).source).toBe(5);
      expect(Other.get(s.root).value).toBe('read from 5');
    } finally {
      engine.customStructureProperties.unregister('test-other-property');
    }
  });

  it("is refused where ANVIL does not apply (a ligand only), naming why; the preset greyed with v5's reason", async () => {
    const { plugin: p, structure } = await setup({ data: hemeCif(), format: 'mmcif' });
    const r = await run(p, 'anvil.show', { structure });
    expect(r.ok).toBe(false);
    expect(r.message).toMatch(/atomic protein chains of 15 residues/);
    expect(p.models.presets.appliesNow(structure, 'ext:anvil-membrane')).toMatch(/15 residues/);
  });
});

describe("ANVIL's preset", () => {
  it('applies the look colored by hydrophobicity and the membrane, as one step (v5)', async () => {
    const { plugin: p, structure } = await setup();
    const before = steps(p);
    const r = await run(p, 'structure.apply-preset', { preset: 'ext:anvil-membrane' });
    expect(r.ok, r.message).toBe(true);
    await p.settle();
    expect(steps(p)).toBe(before + 1);
    expect(row(p, structure).shown).toBe(true);
    expect(p.models.presets.applied(structure).value?.id).toBe('ext:anvil-membrane');
  });
});
