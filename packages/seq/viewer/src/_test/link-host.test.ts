/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The host link (_spec/commands.md "Host link") with a fake host's map, headless on a fake clock: the host's targets are
// arrays of item ids (one Location to many items, many items to one Location), `same` by the arrays' content; one test
// a guarantee (H3): the hover's owner and echoes both ways, a stale hover dropped by `at`, the size gate read by
// `toHost` from `limits`, a pending target held and sent again on the store's `nodeVersion`, one selection message a
// frame, the end at the disposer and at the side's signal, a link made again.

import type { Node } from '@molstar/core/repr/tree';
import { seqToValue } from '@molstar/seq-core/data';
import { createSeqSpec } from '@molstar/seq-core/lang';
import { isEmptyLocation, type Location, location, locationsEqual } from '@molstar/seq-core/query';
import { linkHost as headlessLinkHost, linkStructure as headlessLinkStructure } from '@molstar/seq-viewer/headless';
import { linkHost as entryLinkHost } from '@molstar/seq-viewer/link-host';
import { linkStructure } from '@molstar/seq-viewer/link-structure';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { DefaultSeqViewerSpec } from '../default-spec.js';
import { type HostMap, type HostSide, type LinkHostOptions, linkHost, type SyncLimits } from '../link-host.js';
import { createSeqViewer, type SeqViewer } from '../viewer.js';
import { type Frames, installFrames } from './frames.js';

const X = '/data/x';
const XSection = '/views/main/x';
const More = '/data/more';

/** The host's items, each a list of ranges on `x`: `a` and `b` overlap (a range to two items), `c` is two ranges. */
const Items: Record<string, readonly (readonly [number, number])[]> = {
  a: [[0, 5]],
  b: [[3, 8]],
  c: [
    [10, 12],
    [20, 22],
  ],
  d: [[25, 28]],
};

type Ids = readonly string[];

/** The fake host's map: Locations on `x` to sorted item ids and back; `ready` false: every target waits (pending). */
function itemsMap(host: { ready: boolean }): HostMap<Ids> {
  return {
    toHost(loc: Location, limits: SyncLimits) {
      if (!host.ready) return { target: null, pending: true };
      const part = loc.parts.find((p) => p.system === X);
      if (!part) return { target: null };
      let length = 0;
      for (let i = 0; i < part.ranges.length; i += 2) length += part.ranges[i + 1] - part.ranges[i];
      // the size gate: past it, the coarse form (every item) or nothing
      if (part.ranges.length / 2 > limits.maxRuns || length > limits.maxLength)
        return { target: limits.over === 'skip' ? null : Object.keys(Items) };
      const ids: string[] = [];
      for (const [id, ranges] of Object.entries(Items)) {
        const hit = ranges.some(([s, e]) => {
          for (let i = 0; i < part.ranges.length; i += 2) if (part.ranges[i] < e && part.ranges[i + 1] > s) return true;
          return false;
        });
        if (hit) ids.push(id);
      }
      return { target: ids.length ? ids : null };
    },
    fromHost(ids: Ids) {
      return location({ parts: [{ system: X, ranges: ids.flatMap((id) => (Items[id] ?? []).flat()) }] });
    },
    same: (a, b) => a.length === b.length && a.every((x, i) => x === b[i]),
  };
}

type Told =
  | { readonly kind: 'highlight' | 'select'; readonly target: Ids | null }
  | { readonly kind: 'focus'; readonly target: Ids; readonly durationMs: number };

interface FakeSide extends HostSide<Ids> {
  readonly told: Told[];
  readonly abort: AbortController;
  hover(target: Ids | null, at?: number): void;
  click(target: Ids | null): void;
  readonly listeners: number;
}

/** The host's list as a side: records what it is told and fires its own hover and selection by hand. */
function fakeSide(): FakeSide {
  const told: Told[] = [];
  const abort = new AbortController();
  const hovers = new Set<(t: Ids | null, at?: number) => void>();
  const selects = new Set<(t: Ids | null) => void>();
  const sub = <F>(set: Set<F>, fn: F) => {
    set.add(fn);
    return () => void set.delete(fn);
  };
  return {
    told,
    abort,
    signal: abort.signal,
    highlight: (target) => void told.push({ kind: 'highlight', target }),
    select: (target) => void told.push({ kind: 'select', target }),
    focus: (target, { durationMs }) => void told.push({ kind: 'focus', target, durationMs }),
    onHover: (fn) => sub(hovers, fn),
    onSelect: (fn) => sub(selects, fn),
    hover: (t, at) => {
      for (const f of hovers) f(t, at);
    },
    click: (t) => {
      for (const f of selects) f(t);
    },
    get listeners() {
      return hovers.size + selects.size;
    },
  };
}

/** A sequence of 30 and a source whose region carries a node (the host's data arriving with the store's nodes). */
function itemsSpec(): Node {
  const b = createSeqSpec({ title: 'a host’s items' });
  const node = { kind: 'sequence', params: { alphabet: 'protein', letters: 'CPECGKSF' } } as Node;
  const data = {
    coverage: { systems: [{ name: 'more', length: 8 }], shapes: [{ system: 'more', shape: 'letters' }], levels: [1] },
    pairs: [
      {
        request: { system: 'more', start: 0, end: 8, level: 1, shapes: ['letters'] },
        answer: {
          ok: true,
          tables: { letters: { form: 'letters', start: 0, letters: 'CPECGKSF' } },
          nodes: [{ key: 'late', node }],
        },
      },
    ],
  };
  b.data.source('more', { format: 'seq', value: seqToValue(data as never) });
  const x = b.data.sequence('x', { alphabet: 'protein', letters: 'ACDEFGHIKLMNPQRSTVWYACDEFGHIKL' });
  b.views.view('main', (v) => v.section('x', { of: x }).track('letters').layer('letters', { type: 'letters' }));
  return b.build();
}

let frames: Frames | undefined;
let viewer: SeqViewer | undefined;

afterEach(() => {
  viewer?.retire();
  viewer = undefined;
  frames?.restore();
  frames = undefined;
  vi.useRealTimers();
});

async function make(options: LinkHostOptions = {}, host = { ready: true }) {
  vi.useFakeTimers({ toFake: ['Date', 'performance'] });
  frames = installFrames();
  const v = createSeqViewer({ ...DefaultSeqViewerSpec(), ui: undefined });
  viewer = v;
  await v.load(itemsSpec());
  v.resize(800);
  await v.settle();
  frames.flush();
  const side = fakeSide();
  const dispose = linkHost(v, side, itemsMap(host), options);
  return { v, side, dispose, frames, host };
}

const pointer = { pointer: true };
const hoverX = (v: SeqViewer, position: number) => v.hover.set({ section: XSection, system: X, position }, pointer);
const onX = (...ranges: number[]) => location({ parts: [{ system: X, ranges }] });
const select = (v: SeqViewer, loc: Location) =>
  v.selection.set({ elements: v.selection.value.value.elements, location: loc, shown: loc });

describe('the entries', () => {
  it('linkHost is its own entry and the headless entry’s, beside linkStructure', () => {
    expect(entryLinkHost).toBe(linkHost);
    expect(headlessLinkHost).toBe(linkHost);
    expect(headlessLinkStructure).toBe(linkStructure);
  });
});

describe('linkHost over a fake host’s items', () => {
  it('hover out: one Location to two items; the same items again (a new array) send nothing; none is null', async () => {
    const { v, side } = await make();
    hoverX(v, 4);
    expect(side.told).toEqual([{ kind: 'highlight', target: ['a', 'b'] }]);
    // another position on the same two items: equal by the host's `same`, nothing sent
    hoverX(v, 3);
    expect(side.told).toHaveLength(1);
    hoverX(v, 9);
    expect(side.told[1]).toEqual({ kind: 'highlight', target: null });
  });

  it('a link made again under a resting pointer says its hover again; one with no pointer on the view says nothing', async () => {
    const { v, side, dispose } = await make();
    expect(side.told).toEqual([]);
    hoverX(v, 1);
    dispose();
    side.told.length = 0;
    const next = linkHost(v, side, itemsMap({ ready: true }));
    // (the pointer has not moved: its next message is no new hover)
    hoverX(v, 1);
    expect(side.told).toEqual([{ kind: 'highlight', target: ['a'] }]);
    next();
  });

  it('hover in: an item of two ranges drawn as the link’s hover, never sent back; the pointer takes it (EC-141)', async () => {
    const { v, side } = await make();
    side.hover(['c']);
    expect(v.hover.active).toBe(true);
    expect(locationsEqual(v.hover.location()!, onX(10, 12, 20, 22))).toBe(true);
    expect(side.told).toEqual([]);
    // the pointer takes the hover; the side's late leave clears nothing
    hoverX(v, 25);
    expect(side.told).toEqual([{ kind: 'highlight', target: ['d'] }]);
    side.hover(null);
    expect(v.hover.owner).toBe(pointer);
  });

  it('a stale hover from the side (older than the pointer’s last own) is dropped, a later one taken', async () => {
    const { v, side } = await make();
    hoverX(v, 25);
    const own = performance.now();
    side.hover(['a'], own - 1);
    expect(v.hover.owner).toBe(pointer);
    side.hover(['a'], own + 1);
    expect(v.hover.owner).not.toBe(pointer);
  });

  it('echoes by value both ways: the side’s selection is not sent back, Seq*’s echoed by the side is not either', async () => {
    const { v, side, frames } = await make({ revealOnSelect: 'none' });
    // many items to one Location: the union of their ranges
    side.click(['c', 'd']);
    expect(locationsEqual(v.selection.value.value.shown, onX(10, 12, 20, 22, 25, 28))).toBe(true);
    // an item whose ranges read back as two (`a` overlaps `b`): still the side's own, never sent back
    side.click(['a']);
    expect(locationsEqual(v.selection.value.value.shown, onX(0, 5))).toBe(true);
    frames.flush();
    expect(side.told).toEqual([]);
    // Seq*'s own: sent once; the side echoing it back (a new array of the same items) sends nothing again
    select(v, onX(25, 26));
    frames.flush();
    expect(side.told).toEqual([{ kind: 'select', target: ['d'] }]);
    side.click(['d']);
    frames.flush();
    expect(side.told).toHaveLength(1);
  });

  it('the size gate (EC-167): past the selection’s bounds the coarse form, or nothing with `over: skip`', async () => {
    const units = await make({ limits: { select: { maxRuns: 1, maxLength: 4, over: 'units' } } });
    select(units.v, onX(0, 6));
    units.frames.flush();
    expect(units.side.told).toEqual([{ kind: 'select', target: ['a', 'b', 'c', 'd'] }]);
    units.v.retire();
    frames?.restore();
    const skip = await make({ limits: { select: { maxRuns: 1, maxLength: 4, over: 'skip' } } });
    select(skip.v, onX(0, 6));
    skip.frames.flush();
    expect(skip.side.told).toEqual([]);
  });

  it('a pending target is held, never sent as nothing, and sent again on the store’s nodeVersion (EC-169)', async () => {
    const { v, side, frames, host } = await make();
    hoverX(v, 25);
    select(v, onX(25, 26));
    frames.flush();
    expect(side.told).toHaveLength(2);
    // the host's map waits for its data: the last sent stays, nothing told
    host.ready = false;
    hoverX(v, 4);
    select(v, onX(10, 11));
    frames.flush();
    expect(side.told).toHaveLength(2);
    // the host's data arrives with the store's nodes
    host.ready = true;
    v.store.store.want([{ source: More, system: 'more', start: 0, end: 8, level: 1 }]);
    await v.store.store.whenSettled();
    frames.flush();
    expect(side.told.slice(2)).toEqual([
      { kind: 'highlight', target: ['a', 'b'] },
      { kind: 'select', target: ['c'] },
    ]);
  });

  it('selection out: one message a frame, the last value', async () => {
    const { v, side, frames } = await make();
    for (const end of [2, 12, 26]) select(v, onX(0, end));
    expect(side.told).toEqual([]);
    frames.flushOnce();
    expect(side.told).toEqual([{ kind: 'select', target: ['a', 'b', 'c', 'd'] }]);
  });

  describe('the end, once: the hover goes at both ends, the selection left, listeners off', () => {
    // a selection message waiting for its frame: told by a link that ends, gone with a viewer or a side that goes
    const told = { kind: 'select', target: ['c'] };
    const ends: [string, (x: { side: FakeSide; dispose: () => void }) => void, object[]][] = [
      ['the disposer', (x) => x.dispose(), [told]],
      ['the side’s signal', (x) => x.side.abort.abort(), []],
    ];
    for (const [name, end, selected] of ends)
      it(name, async () => {
        const x = await make();
        hoverX(x.v, 1);
        const lit = x.side.told.splice(0);
        expect(lit).toEqual([{ kind: 'highlight', target: ['a'] }]);
        select(x.v, onX(10, 11));
        end(x);
        x.frames.flush();
        expect(x.side.told).toEqual([...selected, { kind: 'highlight', target: null }]);
        expect(x.side.listeners).toBe(0);
        expect(isEmptyLocation(x.v.selection.value.value.shown)).toBe(false);
        x.dispose();
        x.side.abort.abort();
        expect(x.side.told).toHaveLength(selected.length + 1);
      });

    it('no hover sent: nothing told; the side’s own hover dropped here', async () => {
      const x = await make();
      x.side.hover(['a']);
      x.dispose();
      expect(x.side.told).toEqual([]);
      expect(x.v.hover.active).toBe(false);
    });
  });

  it('linked again over a selection: the side’s shown at once, nothing sent back, the view where it was', async () => {
    const { v, side, dispose, frames, host } = await make();
    dispose();
    const reveal = vi.spyOn(v.addresses, 'revealLocation');
    const again = linkHost(v, { ...side, onSelect: (fn) => (fn(['b']), side.onSelect!(fn)) }, itemsMap(host));
    frames.flush();
    const shown = v.selection.value.value.shown;
    expect(isEmptyLocation(shown)).toBe(false);
    side.click(['b']);
    expect(reveal).not.toHaveBeenCalled();
    side.click(['c']);
    expect(reveal).toHaveBeenCalledTimes(1);
    expect(side.told).toEqual([]);
    again();
  });
});
