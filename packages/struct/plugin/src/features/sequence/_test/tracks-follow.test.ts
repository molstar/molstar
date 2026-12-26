/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// An extension's tracks follow the structure (plugin › Sequence › Tracks, Following): its model or frame, its copies'
// positions, a read that failed for one structure and not another. No DOM.

import type { Node } from '@molstar/core/repr/tree';
import { StructureProperties, type Structure } from '@molstar/model/model/structure';
import { afterEach, describe, expect, it, vi } from 'vitest';
import type { LoadResult } from '../../../load/types.js';
import type { StructPluginInternals } from '../../../plugin.js';
import type { SequenceTrackProvider } from '../../../spec.js';
import { DefaultStructPluginSpec } from '../../../spec-default.js';
import { manualClock, testStructPlugin, trackSays } from '../../../testing.js';
import { assemblyCif } from './copies.js';

let p: StructPluginInternals | undefined;
afterEach(async () => {
  await p?.dispose();
  p = undefined;
});

const clock = manualClock();
async function make(...tracks: SequenceTrackProvider[]) {
  p = (await testStructPlugin({
    features: [...DefaultStructPluginSpec().features!, { id: 'tests', title: 'Tests', sequenceTracks: tracks }],
    replace: true,
    clock,
  })) as StructPluginInternals;
  return p;
}
async function load(q: StructPluginInternals, cif: string) {
  const r = await q.api.data.loadData({ data: cif, format: 'mmcif' }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  await q.settle();
  return (r.value as LoadResult).structures[0];
}
async function run(q: StructPluginInternals, id: string, args: object) {
  const r = await q.commands.run(id as never, args as never);
  if (!r.ok) throw new Error(r.message);
  await q.settle();
  return r;
}
function nodes(q: StructPluginInternals, kind: string, id: string): any[] {
  const out: Node[] = [];
  const walk = (n: Node) => {
    if (n.kind === kind && String(n.id).startsWith(id)) out.push(n);
    if (n.kind === 'view' && n.id === 'text') return;
    for (const c of n.children ?? []) walk(c);
  };
  walk(q.models.sequence.current!.spec.root.value);
  return out;
}
const bars = (q: StructPluginInternals, id: string) => nodes(q, 'values', id).map((n) => n.params.values[0]);
const failures = (q: StructPluginInternals) =>
  q.log.issues.value.filter((i) => i.code === 'struct.sequence.track-failed');

/** `assemblyCif`'s chain in `models` models. */
function modelsCif(models: number, residues = 20) {
  const one = assemblyCif(1, residues);
  const atoms = one.split('\n').filter((l) => l.startsWith('ATOM'));
  const rest = Array.from({ length: models - 1 }, (_, m) =>
    atoms.map((l, i) => l.replace(/^ATOM \d+/, `ATOM ${(m + 1) * residues + i + 1}`).replace(/ 1$/, ` ${m + 2}`)),
  );
  return `${one}${rest.flat().join('\n')}\n`;
}

/** A track of the model's number, its words the same; nothing said of versions. */
const modelTrack = (more: Partial<SequenceTrackProvider> = {}): SequenceTrackProvider => ({
  id: 'tests.model',
  label: 'Model',
  layer: () => ({ values: (at) => at.unit.model.modelNum }),
  cell: (_r, at) => at && { text: String(at.unit.model.modelNum), note: 'model' },
  ...more,
});

describe('a track follows the model', () => {
  it('another model set: its bars, its words and what it reads are that model’s', async () => {
    const asked: number[] = [];
    const read = new Set<object>();
    const q = await make(
      modelTrack({
        prepare: ({ data }) =>
          read.has(data!.model)
            ? undefined
            : Promise.resolve().then(() => {
                asked.push(data!.model.modelNum);
                read.add(data!.model);
              }),
      }),
    );
    const structure = await load(q, modelsCif(3));
    await run(q, 'sequence.add-track', { structure, track: 'tests.model' });
    expect([bars(q, 'tests.model'), asked]).toEqual([[1], [1]]);
    for (const model of [1, 2]) {
      await run(q, 'structure.set-model', { structure, model });
      expect(bars(q, 'tests.model')).toEqual([model + 1]);
      expect(trackSays(q, 'tests.model', 0)).toEqual({ text: String(model + 1), note: 'model' });
    }
    expect(asked).toEqual([1, 2, 3]);
  });

  it('while frames play the band is not described; it says the frame it draws, and follows when they stop', async () => {
    const q = await make(modelTrack());
    const structure = await load(q, modelsCif(4));
    await run(q, 'sequence.add-track', { structure, track: 'tests.model' });
    const root = q.models.sequence.current!.spec.root;
    const before = root.value;
    await run(q, 'trajectory.set-options', { timing: 'sequential', mode: 'loop' });
    await run(q, 'trajectory.play', { structure });
    for (let i = 0; i < 3; i++) {
      clock.step(1000);
      await q.settle();
    }
    // longer than a rest between two frames, still playing
    await new Promise((r) => setTimeout(r, 150));
    const frame = q.models.frames.of(structure).value.frame;
    expect(frame).toBeGreaterThan(0);
    expect(root.value).toBe(before);
    expect(trackSays(q, 'tests.model', 0)).toEqual({ text: '1', note: 'model · frame 1' });
    await run(q, 'trajectory.stop', {});
    expect(bars(q, 'tests.model')).toEqual([frame + 1]);
    expect(trackSays(q, 'tests.model', 0)).toEqual({ text: String(frame + 1), note: 'model' });
  });

  it('frames set one after another are one description; the band stays where it was zoomed', async () => {
    const layer = vi.fn(modelTrack().layer);
    const q = await make(modelTrack({ layer }));
    const structure = await load(q, modelsCif(5));
    await run(q, 'sequence.add-track', { structure, track: 'tests.model' });
    layer.mockClear();
    const { view } = q.models.sequence.current!;
    const section = view.resolved.value!.sections[0].address;
    view.setRange(section, 5, 12);
    const { start, end } = view.get(section)!;
    for (const frame of [1, 2, 3, 4]) await q.commands.run('trajectory.set-frame', { structure, frame });
    await q.settle();
    expect(layer).toHaveBeenCalledTimes(1);
    expect(bars(q, 'tests.model')).toEqual([5]);
    expect(end - start).toBeLessThan(15);
    expect(view.get(section)).toMatchObject({ start, end });
  });

  it('a model set while the band’s viewer takes the structure is followed', async () => {
    const q = await make(modelTrack());
    const structure = await load(q, modelsCif(2));
    await run(q, 'sequence.add-track', { structure, track: 'tests.model' });
    await run(q, 'sequence.show', { structure: null });
    // the show's viewer held while its sources open
    const viewer = q.models.sequence.current!;
    const { load: loads } = viewer;
    let open!: () => void;
    const held = new Promise<void>((r) => (open = r));
    const spy = vi.spyOn(viewer, 'load').mockImplementationOnce(async (...a: Parameters<typeof loads>) => {
      await loads.apply(viewer, a);
      await held;
    });
    const shown = q.commands.run('sequence.show', { structure });
    await vi.waitFor(() => expect(spy).toHaveBeenCalled());
    await q.commands.run('structure.set-model', { structure, model: 1 });
    open();
    await shown;
    await q.settle();
    expect(bars(q, 'tests.model')).toEqual([2]);
  });
});

describe('a track that reads positions', () => {
  const near = (readsPositions?: boolean) => {
    const asked: string[] = [];
    const track: SequenceTrackProvider = {
      id: 'tests.near',
      label: 'Near',
      ...(readsPositions ? { readsPositions } : {}),
      layer: () => ({
        ranges: (at) => {
          asked.push(at.unit.conformation.operator.name);
          return StructureProperties.atom.x(at) < 110 ? 'near' : undefined;
        },
      }),
      cell: (_r, at) => (at && StructureProperties.atom.x(at) < 110 ? 'near' : undefined),
    };
    return { track, asked };
  };
  const rows = (q: StructPluginInternals) =>
    nodes(q, 'ranges', 'tests.near').map((n) => [n.id, ...n.params.rows.start, ...n.params.rows.end]);
  /** How many residues of each copy are near, from the atoms. */
  const truth = (s: Structure) =>
    s.units.map((u) => Array.from(u.elements).filter((e) => u.conformation.x(e) < 110).length);

  it('is asked for each copy of an assembly; another shares what the first copy’s says', async () => {
    const { track, asked } = near(true);
    const q = await make(track);
    const structure = await load(q, assemblyCif(2, 40));
    await run(q, 'sequence.add-track', { structure, track: 'tests.near' });
    const counts = truth(q.models.scene.structureData(structure)!);
    expect(counts).toEqual([15, 2]);
    expect(rows(q)).toEqual([
      ['tests.near-u0', 0, 15],
      ['tests.near-u1', 0, 2],
    ]);
    expect([0, 1].map((unit) => trackSays(q, 'tests.near', 5, { unit }))).toEqual(['near', undefined]);
    expect(new Set(asked).size).toBe(2);
    await q.dispose();

    const shared = near();
    const r = await make(shared.track);
    await run(r, 'sequence.add-track', { structure: await load(r, assemblyCif(2, 40)), track: 'tests.near' });
    expect(new Set(shared.asked).size).toBe(1);
  });

  it('a row that stands for its copies says what they all have; where they differ it says so', async () => {
    const q = await make(near(true).track);
    const structure = await load(q, assemblyCif(12, 40));
    await run(q, 'sequence.add-track', { structure, track: 'tests.near' });
    expect(rows(q)).toEqual([]);
    expect(trackSays(q, 'tests.near', 0)).toEqual({ text: 'Differs', note: 'by copy' });
    expect(trackSays(q, 'tests.near', 30)).toBeUndefined();
  });

  it('another assembly is drawn; a move of the whole changes nothing it reads', async () => {
    const q = await make(near(true).track);
    const structure = await load(q, assemblyCif(2, 40));
    await run(q, 'sequence.add-track', { structure, track: 'tests.near' });
    const root = q.models.sequence.current!.spec.root.value;
    const matrix = [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 50, 0, 0, 1];
    await run(q, 'structure.transform', { structure, matrix });
    expect(q.models.sequence.current!.spec.root.value).toBe(root);
    // the file's coordinates: one chain, unmoved by an operator
    await run(q, 'structure.set-assembly', { structure, assembly: 'model' });
    const [n] = truth(q.models.scene.structureData(structure)!);
    expect(rows(q)).toEqual([['tests.near-u0', 0, n]]);
  });
});

describe("a track's failed read", () => {
  it('is its structure’s: another is asked and said for itself; Retry reads it again', async () => {
    let offline = true;
    const read = new Set<string>();
    const asked: string[] = [];
    const entry = (s?: Structure) => s!.model.entryId;
    const q = await make({
      id: 'tests.report',
      label: 'Report',
      prepare: ({ data }) =>
        read.has(entry(data))
          ? undefined
          : Promise.resolve().then(() => {
              asked.push(entry(data));
              if (offline) throw new Error(`offline (${entry(data)})`);
              read.add(entry(data));
            }),
      layer: ({ data }) => {
        if (!read.has(entry(data))) throw new Error('no report');
        return { values: () => 1 };
      },
    });
    const a = await load(q, assemblyCif(1, 20));
    const b = await load(q, assemblyCif(1, 20).replace(/ASM/g, 'BSM'));
    const tracks = ['letters', 'tests.report'];
    await run(q, 'sequence.show', { structure: a });
    await run(q, 'sequence.set-tracks', { structure: a, tracks });
    await run(q, 'sequence.set-tracks', { structure: b, tracks });
    await run(q, 'sequence.show', { structure: b });
    expect(asked).toEqual(['ASM', 'BSM']);
    expect(failures(q).map((i) => i.message)).toEqual([
      expect.stringContaining('offline (ASM)'),
      expect.stringContaining('offline (BSM)'),
    ]);
    // shown again: said once, not asked at each description
    await run(q, 'sequence.set-colors', { structure: b, theme: 'hydrophobicity' });
    expect(asked).toHaveLength(2);

    const retry = failures(q)[1].action!;
    expect(retry).toMatchObject({ label: 'Retry', params: { structure: b, track: 'tests.report' } });
    const again = await q.commands.run(retry.command as never, retry.params as never);
    expect(again).toMatchObject({ ok: false, message: expect.stringContaining('offline (BSM)') });
    offline = false;
    const steps = q.models.history.steps.value.length;
    await run(q, retry.command, retry.params!);
    expect(bars(q, 'tests.report')).toEqual([1]);
    expect(q.models.history.steps.value).toHaveLength(steps);
    // drawn: nothing left to try
    expect(await q.commands.run(retry.command as never, retry.params as never)).toMatchObject({
      ok: true,
      result: { changed: false },
    });
  });

  it('a default track whose part does not load is said with Retry, which loads it', async () => {
    let gone = true;
    p = (await testStructPlugin({
      features: DefaultStructPluginSpec().features!,
      replace: true,
      extensions: [
        {
          id: 'tests',
          title: 'Tests',
          stub: { sequenceTracks: [{ id: 'tests.model', label: 'Model', auto: () => true }] },
          load: async () => {
            if (gone) throw new Error('gone');
            return { id: 'tests', title: 'Tests', sequenceTracks: [modelTrack()] };
          },
        },
      ],
    })) as StructPluginInternals;
    const structure = await load(p, modelsCif(1));
    await run(p, 'sequence.show', { structure });
    expect(failures(p)).toHaveLength(1);
    gone = false;
    const retry = failures(p)[0].action!;
    await run(p, retry.command, retry.params!);
    expect(bars(p, 'tests.model')).toEqual([1]);
  });
});
