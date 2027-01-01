/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The sequence's parts (plugin › Sequence › Parts): each eager, lazy or left out; what a SeqViewSpec asks for is loaded
// before it is drawn, a part that fails or is not there is said, and another package's Seq* extension is a part too.

import { printJson } from '@molstar/core/repr/codecs/json';
import { createSeqSpec, LettersRegistry } from '@molstar/seq-viewer/headless';
import { afterEach, describe, expect, it, vi } from 'vitest';
import type { LoadResult } from '../../../load/types.js';
import type { StructPluginInternals } from '../../../plugin.js';
import { testStructPlugin } from '../../../testing.js';
import { Focus } from '../../focus/index.js';
import { Hover } from '../../hover/index.js';
import { Selection } from '../../selection/index.js';
import { Sequence } from '../index.js';
import type { AnySequencePart, LazySequencePart, SequencePart } from '../part.js';
import { AllSequenceParts } from '../parts/all.js';
import { FilesPart } from '../parts/files.js';
import { AllLazySequenceParts, LazyRings } from '../parts/lazy.js';
import { RingsPart } from '../parts/rings.js';

/** Another package's extension: a layer type in its namespace. */
const acme: SequencePart = (() => {
  const values = LettersRegistry.find((e) => e.kind === 'layer-type' && e.type.name === 'values');
  const type = { ...(values as { type: object }).type, name: 'acme:bars' };
  return { ...RingsPart, id: 'acme', registry: [{ kind: 'layer-type', type: type as never }] };
})();

let p: StructPluginInternals | undefined;
afterEach(async () => {
  await p?.dispose();
  p = undefined;
});

const make = async (parts?: readonly AnySequencePart[]) =>
  (p = (await testStructPlugin({
    features: [Selection, Focus, Hover, parts ? Sequence.with({ parts }) : Sequence],
  })) as StructPluginInternals);

/** A plasmid as a ring, or as `type` in a section laid out as `layout`. */
function spec(layout: string, type?: string): string {
  const b = createSeqSpec({ title: 'A plasmid' });
  const s = b.data.sequence('s', { alphabet: 'dna', letters: 'ACGTACGTACGT', cyclic: true });
  b.views.view('main', (view) => {
    const section = view.section('ring', { of: s, layout } as never);
    if (type) section.track('t', {}).layer('l', { type } as never);
  });
  return printJson(b.build());
}

async function load(q: StructPluginInternals, data: string) {
  const r = await q.commands.run('data.load-svs', { data });
  expect(r.ok).toBe(true);
  await q.settle();
  const context = (await q.models.sequence.viewer()).context;
  return { codes: (r.value as LoadResult).issues.map((i) => i.code), issues: (r.value as LoadResult).issues, context };
}

describe('the sequence’s parts', () => {
  it('a lazy part is fetched when a SeqViewSpec asks for it, no other', async () => {
    const loads = AllLazySequenceParts.map((l) => ({ ...l, load: vi.fn(l.load) }));
    const q = await make(loads);
    const before = (await q.models.sequence.viewer()).context;
    expect(before.layouts.rings).toBeUndefined();
    const { codes, context } = await load(q, spec('rings'));
    expect(codes).toEqual([]);
    expect(context.layouts.rings).toBeDefined();
    expect(loads.filter((l) => l.load.mock.calls.length).map((l) => l.id)).toEqual(['seq-rings']);
    // once
    await load(q, spec('rings'));
    expect(loads[0].load).toHaveBeenCalledTimes(1);
  });

  it('an eager part is there from the start; the parts and the band’s own are all of Seq*’s built-ins', async () => {
    const { BuiltInRenderRegistry } = await import('@molstar/seq-viewer/headless');
    const q = await make(AllSequenceParts);
    const { context } = await q.models.sequence.viewer();
    expect(context.layouts.rings).toBeDefined();
    const all = [...LettersRegistry, ...AllSequenceParts.flatMap((e) => e.registry)];
    const names = (r: readonly object[]) =>
      r.map((e) => {
        const { kind, type, layout, picture } = e as Record<string, never> & { kind: string };
        return `${kind} ${((type ?? layout ?? picture) as { name: string }).name}`;
      });
    expect(names(all).sort()).toEqual(names(BuiltInRenderRegistry).sort());
  });

  it('every lazy part names what its part draws', async () => {
    for (const lazy of AllLazySequenceParts) {
      const part = await lazy.load();
      expect(part.id).toBe(lazy.id);
      for (const e of part.registry) {
        const { type, layout } = e as unknown as { type?: { name: string }; layout?: { name: string } };
        expect(lazy.draws).toContain((type ?? layout)!.name);
      }
    }
  });

  it('the files part reads a table a SeqViewSpec has', async () => {
    const b = createSeqSpec({ title: 'A table' });
    const s = b.data.sequence('s', { alphabet: 'dna', letters: 'ACGTACGTACGT' });
    const source = b.data.source('file', {
      format: 'tsv',
      value: 'from\tto\n2\t5\n',
      system: 's',
      fields: { start: 'from', end: 'to' },
    });
    const sites = b.data.ranges('sites', { target: s, source });
    b.views.view('main', (v) => {
      v.section('s', { of: s }).track('t', {}).layer('l', { type: 'ranges', data: sites });
    });
    const file = printJson(b.build());
    const without = await make();
    expect((await load(without, file)).codes).toContain('struct.svs.issue');
    await without.dispose();
    expect((await load(await make([FilesPart]), file)).codes).toEqual([]);
  });

  it('a group of tracks folds with no part added', async () => {
    const b = createSeqSpec({ title: 'A group' });
    const s = b.data.sequence('s', { alphabet: 'dna', letters: 'ACGTACGTACGT' });
    b.views.view('main', (v) => {
      const group = v.section('s', { of: s }).group('more', { label: 'More' });
      for (const id of ['a', 'b']) group.track(id, {}).layer('l', { type: 'letters' });
    });
    const q = await make();
    expect((await load(q, printJson(b.build()))).codes).toEqual([]);
    const band = await q.models.sequence.viewer();
    await band.execute('groups.toggle', { address: '/views/main/s/more' });
    expect(band.view.foldedGroups('/views/main/s')).toEqual(['more']);
  });

  it('a source that cannot be read is the load’s issue, naming it', async () => {
    const b = createSeqSpec({ title: 'A file' });
    const source = b.data.source('file', { format: 'chrom-sizes', uri: '/no/such.sizes' });
    const genome = b.data.assembly('g', { name: 'G', source });
    b.views.view('main', (v) => void v.section('s', { of: genome }));
    const { issues } = await load(await make([FilesPart]), printJson(b.build()));
    expect(issues.map((i) => i.message).join()).toMatch(/such\.sizes/);
  });

  it('one left out is said with how to add it, and the rest is drawn', async () => {
    const { codes, issues } = await load(await make(), spec('rings', 'pairs'));
    expect(codes).toContain('struct.sequence.part-missing');
    const { message } = issues.find((i) => i.code === 'struct.sequence.part-missing')!;
    expect(message).toMatch(/pairs, rings/);
    expect(message).toMatch(/Sequence\.with/);
    expect(p!.models.sequence.source.value).toBe('svs');
  });

  it('one that cannot be loaded is the load’s issue, once; the next load fetches it again', async () => {
    let n = 0;
    const flaky: LazySequencePart = {
      ...LazyRings,
      load: async () => {
        if (!n++) throw new Error('offline');
        return RingsPart;
      },
    };
    const q = await make([flaky]);
    const first = await load(q, spec('rings'));
    expect(first.codes).toHaveLength(1);
    expect(first.codes).toContain('struct.sequence.part-failed');
    expect(first.issues[0].message).toMatch(/Rings.*offline/);
    expect(n).toBe(1);
    const second = await load(q, spec('rings'));
    expect(second.codes).toEqual([]);
    expect(second.context.layouts.rings).toBeDefined();
  });

  it('another package’s extension is a part, eager or lazy: asked for by its namespace', async () => {
    const eager = await make([acme]);
    expect((await eager.models.sequence.viewer()).context.types['acme:bars']).toBeDefined();
    await eager.dispose();
    const fetched = vi.fn(async () => acme);
    const q = await make([LazyRings, { id: 'acme', title: 'Bars', load: fetched }]);
    const { codes, context } = await load(q, spec('rings', 'acme:bars'));
    expect(fetched).toHaveBeenCalledTimes(1);
    expect(context.types['acme:bars']).toBeDefined();
    expect(codes).not.toContain('struct.sequence.part-missing');
  });

  it('a change of the spec asks too (an edit)', async () => {
    const q = await make([LazyRings]);
    const { context } = await load(q, spec('tracks'));
    expect(context.layouts.rings).toBeUndefined();
    const viewer = await q.models.sequence.viewer();
    const at = ['views', 'main', 'ring'];
    const o = await viewer.spec.patch('As a ring', { ops: [{ op: 'set', at, key: 'layout', value: 'rings' }] });
    expect(o.ok).toBe(true);
    await q.settle();
    await vi.waitFor(() => expect(context.layouts.rings).toBeDefined());
  });

  it('options of another kind are refused', () => {
    expect(() => Sequence.with({ part: [] } as never)).toThrow(/sequence/);
  });
});
