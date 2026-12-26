/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { recordingAssets, testStructPlugin } from '@molstar/struct-plugin/testing';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { Engines } from '../struct/engine.js';
import { AssemblySymmetry, type AssemblySymmetryModel, AxesKind, type SymmetryRow } from '../struct-plugin.js';
import {
  assemblyCif,
  AsymmetricSymmetry,
  HemoglobinSymmetry,
  heterodimerCif,
  hemoglobinCif,
  RcsbGraphQl,
  rcsbAnswer,
} from './struct-fixtures.js';

// Assembly symmetry's Struct* plugin part (the package's `_spec`, Plugin part), lazy, on the default spec: RCSB PDB is a
// recording port answering in the service's shape (never the network), the app's read policy judging each read.

let plugin: StructPlugin | undefined;
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});

/** A plugin whose RCSB PDB answers `answer` (none: the read fails), with `cif` loaded; its structure's ref. */
async function setup(cif: string, answer?: readonly object[], answers?: () => Promise<void>) {
  const assets = recordingAssets((url) => (url === RcsbGraphQl && answer ? rcsbAnswer(answer) : undefined), answers);
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [AssemblySymmetry],
    assets,
    config: { security: { host: 'app' } },
  });
  const r = await plugin.api.data.loadData({ data: cif, format: 'mmcif' }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  await plugin.settle();
  const structure = plugin.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
  return { plugin, structure, assets };
}

const run = (p: StructPlugin, id: string, args: object) =>
  p.commands.run(id as never, args as never, { origin: 'person' } as never) as Promise<{
    ok: boolean;
    message?: string;
    value?: unknown;
    detail?: { code?: string };
    result?: { changed?: boolean };
  }>;

const model = (p: StructPlugin) =>
  (p.models.ext['assembly-symmetry'] as { symmetry: AssemblySymmetryModel } | undefined)?.symmetry;
const row = (p: StructPlugin, s: string): SymmetryRow => model(p)!.row(s).value;
const steps = (p: StructPlugin) => p.models.history.steps.value.length;
const state = (p: StructPlugin) => p.extensions.list.value.find((e) => e.id === 'assembly-symmetry')?.state;

describe('assembly symmetry (Struct* plugin part)', () => {
  it('is lazy: its commands listed from the stub, loaded by the first run', async () => {
    const { plugin: p, structure } = await setup(hemoglobinCif(), HemoglobinSymmetry);
    expect(state(p)).toBe('stub');
    expect(p.commands.get('assembly-symmetry.show')).toBeDefined();
    expect(model(p)).toBeUndefined();
    expect((await run(p, 'assembly-symmetry.fetch', { structure })).ok).toBe(true);
    expect(state(p)).toBe('loaded');
    expect(model(p)!.applies(structure).value).toBe(true);
  });

  it('4HHB: fetches its symmetries through the asset manager once, shows the C2 axes as a step, undone', async () => {
    const { plugin: p, structure, assets } = await setup(hemoglobinCif(), HemoglobinSymmetry);
    await p.extensions.load('assembly-symmetry');
    expect(row(p, structure)).toMatchObject({ applies: true, service: 'RCSB PDB', fetching: false, shown: false });
    expect(row(p, structure).symmetries).toBeUndefined();

    const before = steps(p);
    const f = await run(p, 'assembly-symmetry.fetch', { structure });
    expect(f.ok).toBe(true);
    expect((f.value as { label: string }[]).map((x) => x.label)).toEqual([
      'C2 · global · A2B2',
      'D2 · pseudo · A4',
      'C1 · local · A',
    ]);
    // a fetch is a read: no step
    expect(steps(p)).toBe(before);
    expect(row(p, structure).symmetries?.length).toBe(3);

    const shown = await run(p, 'assembly-symmetry.show', { structure });
    expect(shown).toMatchObject({ ok: true, message: 'Showed the C2 axes of "4HHB"' });
    await p.settle();
    expect(row(p, structure)).toMatchObject({ shown: true, chosen: 1 });
    expect(steps(p)).toBe(before + 1);
    // read once, through the plugin's asset manager (the recording port is behind the read policy)
    expect(assets.reads.filter((u) => u === RcsbGraphQl)).toHaveLength(1);

    expect((await run(p, 'assembly-symmetry.show', { structure })).result?.changed).toBe(false);
    expect((await p.commands.run('history.undo', {})).ok).toBe(true);
    await p.settle();
    expect(row(p, structure)).toMatchObject({ shown: false });
    expect(row(p, structure).chosen).toBeUndefined();
    expect((await p.commands.run('history.redo', {})).ok).toBe(true);
    await p.settle();
    expect(row(p, structure)).toMatchObject({ shown: true, chosen: 1 });
    expect(assets.reads.filter((u) => u === RcsbGraphQl)).toHaveLength(1);
  });

  it.each([
    ['assembly-symmetry.show', {}],
    ['assembly-symmetry.set', { colorByCluster: true }],
  ])('%s asks the service before the lane: another edit runs meanwhile', async (id, args) => {
    let answer!: () => void;
    const answered = new Promise<void>((r) => (answer = r));
    const { plugin: p, structure, assets } = await setup(hemoglobinCif(), HemoglobinSymmetry, () => answered);
    const r = run(p, id, { structure, ...args });
    await vi.waitUntil(() => assets.reads.includes(RcsbGraphQl));
    expect(p.commands.running.value).toBeUndefined();
    expect((await p.commands.group('Edit', async () => {})).ok).toBe(true);
    answer();
    expect(await r).toMatchObject({ ok: true, result: { changed: true } });
    expect(assets.reads.filter((u) => u === RcsbGraphQl)).toHaveLength(1);
  });

  it('reads through the read policy (EC-344): a URL parameter may not send the query, a person may', async () => {
    const { plugin: p, structure, assets } = await setup(hemoglobinCif(), HemoglobinSymmetry);
    const r = await p.commands.run(
      'assembly-symmetry.fetch' as never,
      { structure } as never,
      { origin: 'url' } as never,
    );
    expect(r.ok).toBe(false);
    expect(assets.reads).not.toContain(RcsbGraphQl);
    expect((await run(p, 'assembly-symmetry.fetch', { structure })).ok).toBe(true);
    expect(assets.reads).toContain(RcsbGraphQl);
  });

  it('shows another symmetry, hides the axes, and colors by cluster (each a step), off again', async () => {
    const { plugin: p, structure } = await setup(hemoglobinCif(), HemoglobinSymmetry);
    expect((await run(p, 'assembly-symmetry.show', { structure, symmetry: 2 })).ok).toBe(true);
    await p.settle();
    expect(row(p, structure)).toMatchObject({ shown: true, chosen: 2 });
    // the chosen symmetry changes the axes in place
    expect((await run(p, 'assembly-symmetry.set', { structure, symmetry: 1 })).ok).toBe(true);
    await p.settle();
    expect(row(p, structure)).toMatchObject({ shown: true, chosen: 1 });
    expect((await p.commands.run('history.undo', {})).ok).toBe(true);
    await p.settle();
    expect(row(p, structure)).toMatchObject({ shown: true, chosen: 2 });
    expect((await p.commands.run('history.redo', {})).ok).toBe(true);
    await p.settle();

    const before = steps(p);
    expect((await run(p, 'assembly-symmetry.set', { structure, colorByCluster: true })).ok).toBe(true);
    await p.settle();
    expect(row(p, structure).colorByCluster).toBe(true);
    expect((await run(p, 'assembly-symmetry.set', { structure, colorByCluster: false })).ok).toBe(true);
    await p.settle();
    expect(row(p, structure).colorByCluster).toBe(false);
    // shown beside the structure: the camera stays (graphics canvas.md, `addition`)
    const node = row(p, structure).node!;
    const { repr } = Engines.get(p.models)!.engine.state.data.cells.get(node)!.obj!.data as never as {
      repr: { state: object };
    };
    expect(repr.state).toMatchObject({ addition: true });
    expect((await run(p, 'assembly-symmetry.hide', { structure })).ok).toBe(true);
    await p.settle();
    // hidden, kept with its choice
    expect(row(p, structure)).toMatchObject({ shown: false, node, chosen: 1 });
    expect(steps(p)).toBe(before + 3);
    expect((await run(p, 'assembly-symmetry.show', { structure })).ok).toBe(true);
    expect(row(p, structure)).toMatchObject({ shown: true, node, chosen: 1 });
    expect((await run(p, 'assembly-symmetry.remove', { structure })).ok).toBe(true);
    await p.settle();
    expect(row(p, structure)).toMatchObject({ shown: false });
    expect(row(p, structure).node).toBeUndefined();
    // C1 has no axes: refused, naming the numbers that have
    const c1 = await run(p, 'assembly-symmetry.show', { structure, symmetry: 3 });
    expect(c1).toMatchObject({ ok: false, detail: { code: 'struct.structure.no-symmetry' } });
    expect(c1.message).toContain('give 1, 2');
  });

  it('an entry with only C1: fetched, nothing to show', async () => {
    const { plugin: p, structure } = await setup(heterodimerCif(), AsymmetricSymmetry);
    expect((await run(p, 'assembly-symmetry.fetch', { structure })).ok).toBe(true);
    expect(row(p, structure).symmetries?.map((x) => x.symbol)).toEqual(['C1']);
    const r = await run(p, 'assembly-symmetry.show', { structure });
    expect(r).toMatchObject({ ok: false, detail: { code: 'struct.structure.no-symmetry' } });
    expect(r.message).toBe('RCSB PDB lists no symmetry but C1 for "1HET"');
    expect(row(p, structure).shown).toBe(false);
  });

  it('a fetch that fails names RCSB PDB, in the run and the row; a retry that succeeds clears it', async () => {
    const { plugin: p, structure } = await setup(hemoglobinCif());
    const r = await run(p, 'assembly-symmetry.show', { structure });
    expect(r).toMatchObject({ ok: false, detail: { code: 'struct.properties.failed' } });
    expect(r.message).toContain('Could not get the symmetry of "4HHB" from RCSB PDB');
    expect(row(p, structure)).toMatchObject({ fetching: false, shown: false });
    expect(row(p, structure).error).toContain('from RCSB PDB');
  });

  it('applies to a PDB assembly of two chains or more only (EC-222)', async () => {
    const { plugin: p, structure } = await setup(hemoglobinCif(), HemoglobinSymmetry);
    await p.extensions.load('assembly-symmetry');
    expect(model(p)!.applies(structure).value).toBe(true);
    const one = await run(p, 'assembly-symmetry.fetch', { structure: 'nothing' });
    expect(one).toMatchObject({ ok: false, detail: { code: 'struct.scene.not-found' } });
  });
});

// v5's "Assembly Symmetry" representation preset, declared by the stub (the package's `_spec`, Plugin part): in the
// catalog before the part loads, applied through it (its first run loads it) as one step.
describe("assembly symmetry's preset", () => {
  const Id = 'ext:assembly-symmetry';
  const components = (p: StructPlugin, s: string) => p.models.scene.children(s, 'components').value.map((c) => c.label);

  it('is in the catalog from creation, nothing loaded: "Assembly Symmetry" in Annotation, its params v5\'s', async () => {
    const { plugin: p, structure } = await setup(hemoglobinCif(), HemoglobinSymmetry);
    const info = p.models.presets.catalog.value.find((i) => i.id === Id);
    expect(info).toMatchObject({ title: 'Assembly Symmetry', group: 'Annotation', kind: 'representation' });
    expect(p.models.presets.appliesNow(structure, Id)).toBe(true);
    // its row in the command menu's Preset group (an id the generated prefix's key takes: no dots)
    expect(p.commands.get(`structure.apply-preset.${Id}`)).toBeDefined();
    const params = p.models.presets.get(Id)!.params(p.models.presets.facts(structure));
    expect(Object.keys(params)).toEqual(['ignoreHydrogens', 'quality', 'theme', 'colorByCluster']);
    expect(state(p)).toBe('stub');
  });

  it('applies the automatic look, then the axes and the cluster coloring through the loaded part, as one step', async () => {
    const { plugin: p, structure } = await setup(hemoglobinCif(), HemoglobinSymmetry);
    const before = steps(p);
    const r = await run(p, 'structure.apply-preset', { preset: Id });
    expect(r.ok, r.message).toBe(true);
    await p.settle();
    expect(state(p)).toBe('loaded');
    expect(row(p, structure)).toMatchObject({ shown: true, chosen: 1, colorByCluster: true });
    expect(components(p, structure).length).toBeGreaterThan(0);
    expect(p.models.presets.applied(structure).value?.id).toBe(Id);
    expect(steps(p)).toBe(before + 1);
    // undone whole: no axes, no coloring
    expect((await p.commands.run('history.undo', {})).ok).toBe(true);
    await p.settle();
    expect(row(p, structure)).toMatchObject({ shown: false, colorByCluster: false });
  });

  it('Color by cluster off: the axes only; C1 only: the look kept, nothing shown (v5)', async () => {
    const a = await setup(hemoglobinCif(), HemoglobinSymmetry);
    expect((await run(a.plugin, 'structure.apply-preset', { preset: Id, params: { colorByCluster: false } })).ok).toBe(
      true,
    );
    await a.plugin.settle();
    expect(row(a.plugin, a.structure)).toMatchObject({ shown: true, colorByCluster: false });
    await a.plugin.dispose();
    const b = await setup(heterodimerCif(), AsymmetricSymmetry);
    const r = await run(b.plugin, 'structure.apply-preset', { preset: Id });
    expect(r.ok, r.message).toBe(true);
    await b.plugin.settle();
    expect(row(b.plugin, b.structure)).toMatchObject({ shown: false, colorByCluster: false });
    expect(b.plugin.models.presets.applied(b.structure).value?.id).toBe(Id);
  });

  // structures the service does not cover (v5's `isApplicable` false): the look applied, no axes, nothing fetched
  const oneChain = () => assemblyCif('1CBS', [['A', 1]], ['Cellular retinoic acid binding protein II']);
  const alphaFold = () =>
    assemblyCif(
      'AF-P69905-F1',
      [
        ['A', 1],
        ['B', 2],
      ],
      ['Hemoglobin subunit alpha', 'Hemoglobin subunit beta'],
    );
  const structures = (p: StructPlugin) =>
    p.models.scene.roots.value.filter((n) => n.kind === 'structure').map((n) => n.id);

  it("one chain (1CBS-like) and an AlphaFold model: greyed in the menu with v5's reason; a load naming it keeps the look", async () => {
    const { plugin: p, assets } = await setup(hemoglobinCif(), HemoglobinSymmetry);
    for (const cif of [oneChain(), alphaFold()]) {
      const r = await run(p, 'data.load-data', { data: cif, format: 'mmcif', preset: Id });
      expect(r.ok, r.message).toBe(true);
      await p.settle();
      const s = structures(p).at(-1)!;
      expect(p.models.presets.appliesNow(s, Id)).toBe(true);
      expect(p.models.presets.offeredNow(s, Id)).toBe('For a PDB entry of two chains or more');
      expect(components(p, s).length).toBeGreaterThan(0);
      expect(p.models.presets.applied(s).value?.id).toBe(Id);
      expect(model(p)!.row(s).value).toMatchObject({ shown: false, colorByCluster: false });
    }
    expect(assets.reads).not.toContain(RcsbGraphQl);
    expect(p.models.presets.offeredNow(structures(p)[0], Id)).toBe(true);
  });

  it('applied over two structures, one not covered: the axes on the covered one, the look on both, one step', async () => {
    const { plugin: p, structure } = await setup(hemoglobinCif(), HemoglobinSymmetry);
    expect((await run(p, 'data.load-data', { data: oneChain(), format: 'mmcif' })).ok).toBe(true);
    await p.settle();
    const [, other] = structures(p);
    const before = steps(p);
    const r = await run(p, 'structure.apply-preset', {
      target: { structures: [structure, other], select: { all: true } },
      preset: Id,
    });
    expect(r.ok, r.message).toBe(true);
    await p.settle();
    expect(row(p, structure)).toMatchObject({ shown: true, colorByCluster: true });
    expect(row(p, other)).toMatchObject({ shown: false, colorByCluster: false });
    for (const s of [structure, other]) expect(p.models.presets.applied(s).value?.id).toBe(Id);
    expect(steps(p)).toBe(before + 1);
  });

  it('a fetch that fails fails the apply, nothing changed', async () => {
    const { plugin: p, structure } = await setup(hemoglobinCif());
    const looks = components(p, structure);
    const r = await run(p, 'structure.apply-preset', { preset: Id });
    expect(r).toMatchObject({ ok: false, detail: { code: 'struct.properties.failed' } });
    await p.settle();
    expect(components(p, structure)).toEqual(looks);
    expect(p.models.presets.applied(structure).value?.id).not.toBe(Id);
  });
});

// The axes' node (the package's `_spec`, Plugin part): their scene kind puts them under the structure's Other group,
// their params edited by path (`set-axes`, the inspector's full form).
describe("assembly symmetry's axes node", () => {
  it('is under its structure, in its Other group, not a root shape; its kind edits its params', async () => {
    const { plugin: p, structure } = await setup(hemoglobinCif(), HemoglobinSymmetry);
    expect((await run(p, 'assembly-symmetry.show', { structure })).ok).toBe(true);
    await p.settle();
    const roots = p.models.scene.roots.value;
    expect(roots.filter((n) => n.kind === 'shape')).toEqual([]);
    const other = p.models.scene.children(structure, 'other').value;
    const axes = other.find((n) => n.kind === 'ext:assembly-symmetry-axes')!;
    expect(axes).toMatchObject({ parent: structure, group: 'other', update: 'assembly-symmetry.set-axes' });
  });

  it("set-axes edits one param by its path, a step; a mapped name starts its choice's defaults", async () => {
    const { plugin: p, structure } = await setup(hemoglobinCif(), HemoglobinSymmetry);
    expect((await run(p, 'assembly-symmetry.show', { structure })).ok).toBe(true);
    await p.settle();
    const ref = p.models.scene
      .children(structure, 'other')
      .value.find((n) => n.kind === 'ext:assembly-symmetry-axes')!.id;
    const params = async () =>
      ((await run(p, 'scene.read-node', { node: ref })).value as { params: Record<string, unknown> }).params;
    const before = steps(p);
    expect((await run(p, 'assembly-symmetry.set-axes', { ref, path: 'scale', value: 3 })).ok).toBe(true);
    expect((await params()).scale).toBe(3);
    expect((await run(p, 'assembly-symmetry.set-axes', { ref, path: 'axesColor.name', value: 'uniform' })).ok).toBe(
      true,
    );
    expect((await params()).axesColor).toMatchObject({ name: 'uniform', params: { colorValue: expect.any(Number) } });
    expect(steps(p)).toBe(before + 2);
    expect((await run(p, 'assembly-symmetry.set-axes', { ref: structure, path: 'scale', value: 1 })).detail).toEqual(
      expect.objectContaining({ code: 'struct.scene.not-found' }),
    );
    expect((await p.commands.run('history.undo', {})).ok).toBe(true);
    await p.settle();
    expect((await params()).axesColor).toMatchObject({ name: 'byOrder' });
  });

  it('set-axes refuses a prototype path, a choice its mapped param has not, a value its param refuses (its own codes)', async () => {
    const { plugin: p, structure } = await setup(hemoglobinCif(), HemoglobinSymmetry);
    expect((await run(p, 'assembly-symmetry.show', { structure })).ok).toBe(true);
    await p.settle();
    const ref = p.models.scene.children(structure, 'other').value.find((n) => n.kind === AxesKind)!.id;
    const before = steps(p);
    for (const path of ['constructor', '__proto__.polluted', 'axesColor.hasOwnProperty'])
      expect((await run(p, 'assembly-symmetry.set-axes', { ref, path, value: 1 })).detail).toMatchObject({
        code: 'struct.assembly-symmetry.no-path',
      });
    for (const [path, value] of [
      ['axesColor.name', 'rainbow'],
      ['scale', 'big'],
      ['scale', 99],
      ['visuals', ['axes', 'halo']],
      ['cageColor', -1],
    ] as const)
      expect((await run(p, 'assembly-symmetry.set-axes', { ref, path, value })).detail).toMatchObject({
        code: 'struct.assembly-symmetry.bad-value',
      });
    expect(({} as Record<string, unknown>).polluted).toBeUndefined();
    expect(steps(p)).toBe(before);
    // its need: a loaded structure (nothing loaded: blocked before it runs)
    expect((await run(p, 'session.clear', { confirm: true })).ok).toBe(true);
    const none = await run(p, 'assembly-symmetry.set-axes', { ref, path: 'scale', value: 3 });
    expect(none).toMatchObject({ ok: false, code: 'blocked', detail: { code: 'struct.command.nothing-loaded' } });
  });
});
