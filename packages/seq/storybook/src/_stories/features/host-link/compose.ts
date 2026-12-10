/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Node } from '@molstar/core/repr/tree';
import { State } from '@molstar/core/reactive';
import { createSeqSpec } from '@molstar/seq-core/lang';
import { type Location, location } from '@molstar/seq-core/query';
import {
  type HostMap,
  type HostSide,
  type LinkHostOptions,
  linkHost,
  type SyncLimits,
} from '@molstar/seq-viewer/link-host';
import type { SeqViewer } from '@molstar/seq-viewer/viewer';

// The host link's story, DOM-free (the story and its headless twin call these): a host's list of items, each a set of
// ranges on one short sequence, its map to and from Locations (ids sorted, compared by content), and `linkHost` between
// it and a viewer, with a log of the messages that crossed (what the story prints and the twin reads).

export const Sequence = '/data/seq';
export const Section = '/views/main/seq';
const Letters = 'MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRV';

/** A host's item: its id, its name and its ranges on the sequence (0-based, end exclusive). */
export interface Item {
  readonly id: string;
  readonly name: string;
  readonly ranges: readonly (readonly [number, number])[];
}

/** The host's items: 1 and 2 overlap (a position to two items), 3 is two ranges (an item to two ranges). */
export const Items: readonly Item[] = [
  { id: 'item-1', name: 'Item 1', ranges: [[0, 8]] },
  { id: 'item-2', name: 'Item 2', ranges: [[5, 14]] },
  {
    id: 'item-3',
    name: 'Item 3',
    ranges: [
      [17, 21],
      [30, 34],
    ],
  },
  { id: 'item-4', name: 'Item 4', ranges: [[23, 28]] },
];

/** The sequence and a view of it: its letters and a track of the items' ranges. */
export function itemsSpec(): Node {
  const b = createSeqSpec({ title: 'a host’s items' });
  const seq = b.data.sequence('seq', { alphabet: 'protein', letters: Letters });
  const rows = Items.flatMap((it) => it.ranges.map(([start, end]) => ({ start, end, id: it.name })));
  const items = b.data.ranges('items', {
    target: seq,
    rows: { start: rows.map((r) => r.start), end: rows.map((r) => r.end), id: rows.map((r) => r.id) },
  });
  b.views.view('main', (v) => {
    const s = v.section('seq', { of: seq });
    s.track('letters').layer('letters', { type: 'letters' });
    s.track('items').layer('items', { type: 'ranges', data: items });
  });
  return b.build();
}

/** A target: the ids of the items, sorted. */
export type ItemIds = readonly string[];

const byId = new Map(Items.map((it) => [it.id, it]));

/**
 * The host's map: a Location on the sequence to the items it touches (past the size gate every item, or none with
 * `over: skip`), items to the union of their ranges, two targets the same when they name the same ids.
 */
export function itemsMap(): HostMap<ItemIds> {
  return {
    toHost(loc: Location, limits: SyncLimits) {
      const part = loc.parts.find((p) => p.system === Sequence);
      if (!part) return { target: null };
      let length = 0;
      for (let i = 0; i < part.ranges.length; i += 2) length += part.ranges[i + 1] - part.ranges[i];
      if (part.ranges.length / 2 > limits.maxRuns || length > limits.maxLength)
        return { target: limits.over === 'skip' ? null : Items.map((it) => it.id) };
      const ids: string[] = [];
      for (const it of Items) {
        const hit = it.ranges.some(([s, e]) => {
          for (let i = 0; i < part.ranges.length; i += 2) if (part.ranges[i] < e && part.ranges[i + 1] > s) return true;
          return false;
        });
        if (hit) ids.push(it.id);
      }
      return { target: ids.length ? ids : null };
    },
    fromHost(ids: ItemIds) {
      return location({
        parts: [{ system: Sequence, ranges: ids.flatMap((id) => (byId.get(id)?.ranges ?? []).flat()) }],
      });
    },
    same: (a, b) => a.length === b.length && a.every((x, i) => x === b[i]),
  };
}

/** The host's list: what Seq* lit and selected in it, and its own hover and selection told to the link. */
export class FakeItems {
  /** What Seq* lit (its hover) and selected, as the host shows them. */
  readonly lit = new State<ItemIds>([]);
  readonly selected = new State<ItemIds>([]);
  /** The ids the link told the host to focus, last. */
  readonly focused = new State<ItemIds>([]);
  private readonly hovers = new Set<(t: ItemIds | null) => void>();
  private readonly selects = new Set<(t: ItemIds | null) => void>();
  private readonly abort = new AbortController();

  readonly side: HostSide<ItemIds> = {
    highlight: (t) => this.lit.set(t ?? []),
    select: (t) => this.selected.set(t ?? []),
    focus: (t) => this.focused.set(t),
    onHover: (fn) => this.listen(this.hovers, fn),
    onSelect: (fn) => this.listen(this.selects, fn),
    signal: this.abort.signal,
  };

  /** The pointer over an item of the list (`null`: it left). */
  hover(id: string | null): void {
    for (const f of this.hovers) f(id === null ? null : [id]);
  }

  /** A click on an item: it alone selected, or with `toggle` added or removed; `null` clears. */
  click(id: string | null, toggle = false): void {
    const now = this.selected.value;
    const next =
      id === null ? [] : toggle ? (now.includes(id) ? now.filter((x) => x !== id) : [...now, id].sort()) : [id];
    this.selected.set(next);
    for (const f of this.selects) f(next.length ? next : null);
  }

  dispose(): void {
    this.abort.abort();
  }

  private listen<F>(set: Set<F>, fn: F): () => void {
    set.add(fn);
    return () => void set.delete(fn);
  }
}

const names = (ids: ItemIds | null) => (ids?.length ? ids.map((id) => byId.get(id)?.name ?? id).join(', ') : 'nothing');

export interface ItemsLink {
  readonly host: FakeItems;
  /** The last messages in either direction, newest last: `→` what Seq* told the host, `←` what the host told. */
  readonly log: State<readonly string[]>;
  dispose(): void;
}

const LogLines = 10;

/** The host's list linked to a settled viewer of `itemsSpec`, its side logged both ways. */
export function linkItems(viewer: SeqViewer, options: LinkHostOptions = {}): ItemsLink {
  const host = new FakeItems();
  const log = new State<readonly string[]>([]);
  const push = (line: string) => log.set([...log.value.slice(1 - LogLines), line]);
  const { side } = host;
  const logged: HostSide<ItemIds> = {
    ...side,
    highlight: (t) => {
      push(`→ highlight ${names(t)}`);
      side.highlight(t);
    },
    select: (t) => {
      push(`→ select ${names(t)}`);
      side.select(t);
    },
    focus: (t, o) => {
      push(`→ focus ${names(t)} over ${o.durationMs} ms`);
      side.focus(t, o);
    },
    onHover: (fn) =>
      side.onHover!((t) => {
        push(`← hover ${names(t)}`);
        fn(t);
      }),
    onSelect: (fn) =>
      side.onSelect!((t) => {
        push(`← select ${names(t)}`);
        fn(t);
      }),
  };
  const unlink = linkHost(viewer, logged, itemsMap(), options);
  return {
    host,
    log,
    dispose() {
      unlink();
      host.dispose();
    },
  };
}
