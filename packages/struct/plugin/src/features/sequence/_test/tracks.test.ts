/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// An extension's tracks (plugin › Sequence › Tracks) on 1TUP (three protein chains, two DNA strands), with no DOM: one
// function of a residue drawn a chain each, its own words, where it applies, its data read first and drawn again.

import { readFileSync } from 'node:fs';
import type { Node } from '@molstar/core/repr/tree';
import { StructureProperties } from '@molstar/model/model/structure';
import type { SeqViewer, TrackReading } from '@molstar/seq-viewer/headless';
import { afterEach, describe, expect, it } from 'vitest';
import type { LoadResult } from '../../../load/types.js';
import type { StructPluginInternals } from '../../../plugin.js';
import type { LazyStructExtension, SequenceTrackProvider } from '../../../spec.js';
import { testStructPlugin } from '../../../testing.js';
import { Focus } from '../../focus/index.js';
import { Hover } from '../../hover/index.js';
import { Selection } from '../../selection/index.js';
import { Sequence } from '../index.js';

let p: StructPluginInternals | undefined;
afterEach(async () => {
  await p?.dispose();
  p = undefined;
});

/** The band of 1TUP with a lazy extension's track, its stub's `applies` when given. */
async function make(track: Omit<SequenceTrackProvider, 'id' | 'label'>, applies?: SequenceTrackProvider['applies']) {
  const names = { id: 'test.track', label: 'Test track' };
  const extension: LazyStructExtension = {
    id: 'test-tracks',
    title: 'Test tracks',
    stub: { sequenceTracks: [{ ...names, ...(applies ? { applies } : {}) }] },
    load: async () => ({ id: 'test-tracks', title: 'Test tracks', sequenceTracks: [{ ...names, ...track }] }),
  };
  p = (await testStructPlugin({
    features: [Selection, Focus, Hover, Sequence],
    extensions: [extension],
  })) as StructPluginInternals;
  const bytes = new Uint8Array(readFileSync(new URL('../../../../../../../data/examples/1tup.bcif', import.meta.url)));
  const r = await p.commands.run('data.load-files', { files: [{ name: '1tup.bcif', bytes }] });
  if (!r.ok) throw new Error(r.message);
  await p.settle();
  return { q: p, ref: (r.value as LoadResult).structures[0] };
}
const add = async (q: StructPluginInternals) => {
  const r = await q.commands.run('sequence.add-track', { track: 'test.track' });
  await q.settle();
  return r;
};
/** The described view's nodes of the track, by kind (the text view repeats the first's layers). */
function nodes(q: StructPluginInternals, kind: string): Node[] {
  const out: Node[] = [];
  const walk = (n: Node) => {
    if (n.kind === kind && String(n.id).startsWith('test.track')) out.push(n);
    if (n.kind === 'view' && n.id === 'text') return;
    for (const c of n.children ?? []) walk(c);
  };
  walk((q.models.sequence.current as SeqViewer).spec.root.value);
  return out;
}
const say = (q: StructPluginInternals, r: Partial<TrackReading>) =>
  q.models.sequence.cells!['test.track']({
    track: 'test.track',
    type: 'values',
    system: '',
    position: 0,
    number: '',
    ...r,
  });
const unit = (q: StructPluginInternals, chain: string) =>
  q.models.sequence.current!.view.resolved.value!.sections[0].blocks!.find((b) => b.label === chain)!.axis.system;

it('a message names a track as its row does, never by its id', async () => {
  const { q } = await make({ layer: () => undefined });
  const say = async (id: string) => (await q.commands.run(id as 'sequence.add-track', { track: 'test.track' })).message;
  expect(await say('sequence.add-track')).toBe("Added the track 'Test track'");
  expect(await say('sequence.remove-track')).toBe("Removed the track 'Test track'");
  expect(await say('sequence.remove-track')).toBe("The track 'Test track' is not shown");
  expect((await q.commands.run('sequence.add-track', { track: 'letters' })).message).toBe(
    "The track 'Residues' is shown already",
  );
});

describe('a track is one function of a residue', () => {
  it('values: a node a chain on its positions, missing where it has none; the cell reads the same residue', async () => {
    const { auth_seq_id } = StructureProperties.residue;
    const isC = (chain: string) => chain === 'C';
    const value: NonNullable<ReturnType<SequenceTrackProvider['layer']>>['values'] = (at) =>
      isC(StructureProperties.chain.label_asym_id(at)) && auth_seq_id(at) !== 95 ? auth_seq_id(at) : undefined;
    const { q } = await make({
      layer: () => ({ values: value, domain: [0, 300] }),
      cell: (_r, at) => {
        const v = at && value(at);
        return v === undefined ? undefined : { text: `#${v}`, note: 'test' };
      },
    });
    expect((await add(q)).ok).toBe(true);
    // chain C alone has any: one node, one layer, under the track's name
    const data = nodes(q, 'values');
    expect(data).toHaveLength(1);
    const list = [...(data[0].params?.values as Float32Array)];
    expect(list.slice(0, 3)).toEqual([94, Number.NaN, 96]);
    expect(nodes(q, 'track')[0].params?.label).toBe('Test track');
    expect(nodes(q, 'layer').map((l) => l.params)).toMatchObject([{ type: 'values', domain: [0, 300] }]);
    expect(say(q, { system: unit(q, 'C'), position: 0 })).toEqual({ text: '#94', note: 'test' });
    expect(say(q, { system: unit(q, 'C'), position: 1 })).toBeUndefined();
    // not modeled, and a system the band does not link: no residue
    expect(say(q, { system: unit(q, 'C'), position: 218 })).toBeUndefined();
    expect(say(q, { system: 'other' })).toBeUndefined();
  });

  it('ranges: consecutive residues of one category are one range; no words of its own: as Seq* reads it', async () => {
    const { q } = await make({
      layer: () => ({
        ranges: (at) => {
          const n = StructureProperties.residue.auth_seq_id(at);
          return n >= 100 && n < 105 ? 'a' : n === 105 ? 'b' : undefined;
        },
      }),
    });
    await add(q);
    const rows = nodes(q, 'ranges').map((n) => n.params?.rows as Record<string, ArrayLike<unknown>>);
    expect(rows).toHaveLength(3);
    expect([[...(rows[0].start as number[])], [...(rows[0].end as number[])]]).toEqual([
      [6, 11],
      [11, 12],
    ]);
    expect(say(q, { type: 'values', value: 3 })).toEqual({ text: '3' });
  });
});

describe('where a track applies', () => {
  it('is offered and added only there: refused with the reason, the band unchanged', async () => {
    const { q, ref } = await make({ layer: () => ({ type: 'ruler' }) }, () => 'For another structure');
    const offered = q.models.sequence.tracksOf(ref);
    expect(offered.value.map((t) => t.id)).toEqual(['ruler', 'letters', 'secondary']);
    const steps = q.models.history.steps.value.length;
    expect(await add(q)).toMatchObject({ ok: false, message: 'For another structure' });
    expect(q.models.history.steps.value).toHaveLength(steps);
    // one a session's band has is listed, to be taken away
    await q.commands.run('sequence.set-tracks', { tracks: ['ruler', 'test.track'] });
    expect(offered.value.map((t) => t.id)).toContain('test.track');
  });
});

describe("a track's data", () => {
  it('read before the track is added, once; a read that fails leaves the band as it is', async () => {
    let read = 0;
    let fail = true;
    let data: number | undefined;
    const { q, ref } = await make({
      prepare: () =>
        data === undefined
          ? Promise.resolve().then(() => {
              read++;
              if (fail) throw new Error('the server did not answer');
              data = 7;
            })
          : undefined,
      layer: () => ({ values: () => data }),
    });
    expect(await add(q)).toMatchObject({ ok: false, message: expect.stringContaining('did not answer') });
    expect(q.models.sequence.band(ref).tracks).not.toContain('test.track');
    fail = false;
    expect((await add(q)).ok).toBe(true);
    expect(read).toBe(2);
    expect((nodes(q, 'values')[0].params?.values as Float32Array)[0]).toBe(7);
  });

  it('a band given the track unread (a session) reads it; one that cannot be read is said once, and stays in the band', async () => {
    let read = 0;
    const { q } = await make({
      // asks again whatever it has: never a loop
      prepare: async () => {
        read++;
        throw new Error('offline');
      },
      layer: () => {
        throw new Error('no data');
      },
    });
    await q.commands.run('sequence.set-tracks', { tracks: ['ruler', 'letters', 'test.track'] });
    await q.settle();
    expect(read).toBe(1);
    expect(nodes(q, 'layer')).toHaveLength(0);
    expect(q.log.issues.value.filter((i) => i.code === 'struct.sequence.track-failed')).toHaveLength(1);
    expect(q.models.sequence.band(q.models.sequence.structure.value!).tracks).toContain('test.track');
  });

  it('a band given the track unread: read beside it, then drawn, no warning', async () => {
    let data: number | undefined;
    const { q } = await make({
      prepare: () => (data === undefined ? Promise.resolve().then(() => void (data = 7)) : undefined),
      layer: () => ({ values: () => data }),
    });
    await q.commands.run('sequence.set-tracks', { tracks: ['letters', 'test.track'] });
    await q.settle();
    expect((nodes(q, 'values')[0].params?.values as Float32Array)[0]).toBe(7);
    expect(q.log.issues.value.filter((i) => i.code === 'struct.sequence.track-failed')).toEqual([]);
  });

  it('its version changed at an engine update: drawn again; the same: left as it is', async () => {
    let value = 1;
    const { q, ref } = await make({ layer: () => ({ values: () => value }), version: () => value });
    await add(q);
    const first = () => (nodes(q, 'values')[0].params?.values as Float32Array)[0];
    const root = (q.models.sequence.current as SeqViewer).spec.root.value;
    await q.commands.run('structure.set-visible' as never, { ref, visible: false } as never);
    await q.settle();
    expect((q.models.sequence.current as SeqViewer).spec.root.value).toBe(root);
    value = 2;
    await q.commands.run('representation.set', { target: 'polymer', type: 'ball-and-stick' } as never);
    await q.settle();
    expect(first()).toBe(2);
  });
});
