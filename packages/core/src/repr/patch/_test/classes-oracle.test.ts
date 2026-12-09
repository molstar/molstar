/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Change classes (_spec/patches.md "Patches", Change classes) against an oracle that walks both roots, seeded, with and
// without a language: every addressed node carries its lineage in custom data (`uid`, and `gen` bumped by a replace),
// so the oracle knows what was made, removed, moved and kept without the draft; it reads the op log only for what the
// roots cannot say (which keys an op wrote, which rows a `set-rows` wrote). Its trees hold refs in params, in anonymous
// children and in a data form's args, a custom key, a column and an ordered kind; besides single ops it draws the
// sequences that once misclassed (a container inserted, a node moved in and renamed; a move out and back; an insert
// then a remove). Quick: a few seeds; medium: a sweep of 600.

import { describe, expect, it } from 'vitest';
import { type ApplyOptions, applyPatch, type ClassedChange, classifyChanges, type Op } from '../../patch.js';
import { defineLanguage } from '../../schema/check.js';
import type { RowSet } from '../../schema/index.js';
import {
  type Address,
  type AddressAtom,
  address,
  isAddressAtom,
  type Node,
  printAddress,
  type Remark,
  remarksEqual,
  resolveAddress,
  type Value,
  valuesEqual,
} from '../../tree/index.js';

const params = {
  label: { type: 'string', doc: 'A label.' },
  link: { type: 'ref', doc: 'A ref.' },
  cols: { type: 'column', of: 'float32', doc: 'A column.' },
} as const;
/** Boxes and seqs (ordered) of leaves and bags; a bag's children have no ids: items (a ref) and pointers (a data form). */
const Lang = defineLanguage({
  id: 'oc',
  version: '1.0.0',
  root: 'doc',
  doc: 'Change classes against an oracle.',
  kinds: {
    doc: { doc: 'The root.', parents: [] },
    box: { doc: 'A set of children.', parents: ['doc', 'box', 'seq'], ids: 'required', params },
    seq: { doc: 'An ordered list.', parents: ['doc', 'box', 'seq'], ids: 'required', ordered: true, params },
    leaf: { doc: 'A leaf.', parents: ['box', 'seq'], ids: 'required', params },
    bag: { doc: 'Children without ids.', parents: ['box', 'seq'], ids: 'required' },
    item: { doc: 'An item.', parents: ['bag'], ids: 'forbidden', params: { link: params.link } },
    ptr: {
      doc: 'A pointer, a data form.',
      parents: ['bag'],
      ids: 'forbidden',
      data: { args: [{ name: 'to', type: 'ref', doc: 'What it points at.' }] },
    },
  },
});

function rng(seed: number) {
  let s = seed >>> 0;
  return () => {
    s = (s + 0x6d2b79f5) >>> 0;
    let t = s;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

const Ids = ['a', 'b', 'c', 'd', 'e'];
const at = (a: Address) => address(printAddress(a));

/** Every addressed node of a root, with its address. */
function nodesOf(root: Node): { node: Node; at: Address }[] {
  const out: { node: Node; at: Address }[] = [];
  const walk = (n: Node, a: Address) => {
    out.push({ node: n, at: a });
    for (const c of n.children ?? []) if (c.id !== undefined) walk(c, [...a, c.id]);
  };
  walk(root, []);
  return out;
}

const isContainer = (n: Node) => n.kind === 'doc' || n.kind === 'box' || n.kind === 'seq';
const uidOf = (n: Node) => (n.custom as { uid?: string } | undefined)?.uid ?? 'root';

/** What the op log says of a node (by uid) that the roots cannot: the keys an op wrote, the rows set-rows wrote. */
interface Log {
  readonly keys: Map<string, Set<string>>;
  readonly rows: Map<string, Set<number>>;
}

class Gen {
  private uid = 0;
  constructor(readonly r: () => number) {}
  pick<T>(xs: readonly T[]): T {
    return xs[Math.floor(this.r() * xs.length)];
  }
  /** A fresh node: a leaf, a bag, or a box or seq of up to `depth` levels, each with its lineage. */
  node(id: string, depth: number, links: readonly Address[], uid = `u${this.uid++}`, gen = 0): Node {
    const kind = depth <= 0 ? this.pick(['leaf', 'leaf', 'bag']) : this.pick(['leaf', 'box', 'seq', 'box', 'bag']);
    const custom = { uid, gen, ...(this.r() < 0.2 ? { note: this.pick(['m', 'n']) } : {}) };
    if (kind === 'bag') {
      const kids: Node[] = [];
      for (let i = Math.floor(this.r() * 3); i > 0; i--) {
        const to = links.length ? at(this.pick(links)) : at([]);
        kids.push(this.r() < 0.5 ? { kind: 'item', params: { link: to } } : { kind: 'ptr', args: [to] });
      }
      return { kind, id, custom, ...(kids.length ? { children: kids } : {}) };
    }
    const p: Record<string, Value> = {};
    if (this.r() < 0.5) p.label = this.pick(['p', 'q']);
    if (links.length && this.r() < 0.5) p.link = at(this.pick(links));
    if (this.r() < 0.3) p.cols = Float32Array.of(1, 2, 3, 4);
    const n: Node = { kind, id, ...(Object.keys(p).length ? { params: p } : {}), custom };
    if (kind === 'leaf') return n;
    const ids = Ids.filter(() => this.r() < 0.5);
    return { ...n, children: ids.map((c) => this.node(c, depth - 1, links)) };
  }
  private place() {
    return this.r() < 0.3 ? { last: true as const } : { after: null };
  }
  /** One op, or a short sequence drawn on `root` (each step's addresses as the steps before leave them). */
  ops(root: Node): Op[] {
    const all = nodesOf(root);
    const nodes = all.filter((n) => n.at.length);
    if (!nodes.length) return [];
    const containers = all.filter((n) => isContainer(n.node));
    const { node, at: a } = this.pick(nodes);
    const links = all.map((n) => n.at);
    const free = (p: Node) => Ids.filter((i) => !(p.children ?? []).some((c) => c.id === i));
    const roll = this.r();
    if (roll < 0.08) return [{ op: 'set', at: a, key: 'label', value: this.pick(['p', 'q', 'r']) }];
    if (roll < 0.11) return [{ op: 'unset', at: a, key: 'label' }];
    if (roll < 0.15) return [{ op: 'set', at: a, key: 'link', value: at(this.pick(links)) }];
    if (roll < 0.18) return [{ op: 'set', at: a, key: 'note', value: this.pick(['m', 'n', 'o']), where: 'custom' }];
    if (roll < 0.24) {
      if (!node.params?.cols) return [];
      const from = Math.floor(this.r() * 3);
      const values = Float32Array.of(this.pick([1, 9]), this.pick([2, 8]));
      const rows = this.r() < 0.5 ? { from, count: 2 } : { rows: Int32Array.of(from, 3) };
      return [{ op: 'set-rows', at: a, key: 'cols', rows, values }];
    }
    if (roll < 0.31) {
      const p = this.pick(containers);
      return [{ op: 'insert', parent: p.at, place: this.place(), node: this.node(this.pick(Ids), 1, links) }];
    }
    if (roll < 0.37) return [{ op: 'remove', at: a }];
    if (roll < 0.57) {
      const same = this.r() < 0.4;
      const p = same ? all.find((n) => printAddress(n.at) === printAddress(a.slice(0, -1)))! : this.pick(containers);
      const kids = (p.node.children ?? []).filter((c) => c !== node && c.id !== undefined);
      const place = this.r() < 0.4 || !kids.length ? this.place() : { after: this.pick(kids).id! };
      return [{ op: 'move', at: a, parent: p.at, place, ...(this.r() < 0.4 ? { rename: this.pick(Ids) } : {}) }];
    }
    if (roll < 0.64) {
      const { uid, gen } = node.custom as { uid: string; gen: number };
      return [{ op: 'replace', at: a, node: this.node(node.id!, 1, links, uid, gen + 1) }];
    }
    if (roll < 0.72) {
      const remarks: Remark[] = this.r() < 0.3 ? [] : [{ type: 'comment', text: this.pick(['x', 'y']), at: 'head' }];
      return [{ op: 'remark', at: this.r() < 0.2 ? [] : a, remarks }];
    }
    if (roll < 0.82) {
      // a container inserted, a node moved into it, then renamed there
      const p = this.pick(containers);
      const q = this.pick(free(p.node));
      if (!q || isUnder(p.at, a)) return [];
      const in_ = [...p.at, q];
      const n = this.node(q, 0, links);
      return [
        { op: 'insert', parent: p.at, place: this.place(), node: { ...n, kind: this.pick(['box', 'seq']) } },
        { op: 'move', at: a, parent: in_, place: { last: true } },
        { op: 'move', at: [...in_, node.id!], parent: in_, place: { after: null }, rename: this.pick(Ids) },
      ];
    }
    if (roll < 0.92) {
      // out and back: to another container, then back under its old parent, its place or another
      const p = this.pick(containers);
      const id = node.id!;
      if (isUnder(p.at, a) || free(p.node).indexOf(id) < 0) return [];
      return [
        { op: 'move', at: a, parent: p.at, place: this.place() },
        { op: 'move', at: [...p.at, id], parent: a.slice(0, -1), place: this.place() },
      ];
    }
    if (roll < 0.96) {
      // a replace then a move: one structural entry with where it was
      const { uid, gen } = node.custom as { uid: string; gen: number };
      const p = this.pick(containers);
      const id = this.pick(Ids);
      if (isUnder(p.at, a) || (free(p.node).indexOf(id) < 0 && p.node !== node)) return [];
      return [
        { op: 'replace', at: a, node: this.node(node.id!, 1, links, uid, gen + 1) },
        { op: 'move', at: a, parent: p.at, place: this.place(), rename: id },
      ];
    }
    // an insert then a remove of the same node
    const p = this.pick(containers);
    const id = this.pick(free(p.node));
    if (!id) return [];
    return [
      { op: 'insert', parent: p.at, place: this.place(), node: this.node(id, 1, links) },
      { op: 'remove', at: [...p.at, id] },
    ];
  }
}

const isUnder = (a: Address, prefix: Address) => a.length >= prefix.length && prefix.every((s, i) => a[i] === s);

interface Seen {
  readonly node: Node;
  readonly at: Address;
  readonly parent: string | undefined;
  readonly gen: number;
}

/** The addressed nodes of a root by uid (the root's `root`). */
function lineage(root: Node): Map<string, Seen> {
  const out = new Map<string, Seen>();
  const walk = (n: Node, a: Address, parent: string | undefined) => {
    out.set(uidOf(n), { node: n, at: a, parent, gen: (n.custom as { gen?: number } | undefined)?.gen ?? 0 });
    for (const k of n.children ?? []) if (k.id !== undefined) walk(k, [...a, k.id], uidOf(n));
  };
  walk(root, [], undefined);
  return out;
}

/** Rows as a list of numbers. */
const rowsOf = (r: RowSet) => ('rows' in r ? [...r.rows] : Array.from({ length: r.count }, (_, i) => r.from + i));

const str = (c: ClassedChange) =>
  [
    c.class,
    printAddress(c.at),
    c.was ? printAddress(c.was) : '',
    c.where ?? '',
    (c.keys ?? []).join(','),
    (c.rows ?? []).map((r) => `${r.key}:${rowsOf(r.rows).join('.')}`).join(','),
  ].join(' ') + (c.removed ? ' removed' : '');

/** The refs of a bag's anonymous children. */
const anonymousRefs = (n: Node): Value[] =>
  (n.children ?? []).filter((c) => c.id === undefined).map((c) => [c.params?.link ?? null, ...(c.args ?? [])]);

/** The classes from both roots and the log: what must be, and the removed entries that may be (moved into a removed subtree). */
function oracle(before: Node, after: Node, log: Log, language: boolean): { must: Set<string>; removed: Set<string> } {
  const o = lineage(before);
  const n = lineage(after);
  const must = new Set<string>();
  const removed = new Set<string>();
  const kept = (uid: string) => o.has(uid) && n.has(uid) && o.get(uid)!.gen === n.get(uid)!.gen;
  const names = (v: Value | undefined) =>
    isAddressAtom(v) && !!resolveAddress(after, (v as AddressAtom).pattern.segments as Address);
  for (const [uid, x] of n) {
    const was = o.get(uid);
    const here = printAddress(x.at);
    // a move: another parent or another id, but never the same address (another parent there, a limit of `Changes`)
    const moves =
      !!was?.parent &&
      !!x.parent &&
      (was.parent !== x.parent || was.node.id !== x.node.id) &&
      printAddress(was.at) !== here;
    if (!kept(uid) && x.parent && kept(x.parent)) {
      // made (inserted or replaced); replaced and moved, with where it was
      must.add(str({ class: 'structural', at: x.at, ...(moves ? { was: was!.at } : {}) }));
      continue;
    }
    if (moves) must.add(str({ class: was!.parent !== x.parent ? 'reparent' : 'rename', at: x.at, was: was!.at }));
    if (!kept(uid)) continue;
    const written = log.keys.get(uid);
    for (const where of ['params', 'custom'] as const) {
      const keys = where === 'params' ? ['cols', 'label', 'link'] : ['note'];
      const value: string[] = [];
      const relink: string[] = [];
      for (const k of keys) {
        const now = x.node[where]?.[k];
        if (valuesEqual(was!.node[where]?.[k], now)) continue;
        const site = where === 'params' ? k : `custom:${k}`;
        // changed only by a rewrite (no op wrote it, no set-rows), and naming a node: a relink
        if (k === 'link' && !written?.has(site) && names(now)) relink.push(k);
        else value.push(k);
      }
      const rows = value.includes('cols') && !written?.has('cols') ? log.rows.get(uid) : undefined;
      const columns = rows ? [{ key: 'cols', rows: { rows: Int32Array.from([...rows].sort((a, b) => a - b)) } }] : [];
      if (value.length) must.add(str({ class: 'value', at: x.at, keys: value, where, rows: columns }));
      if (relink.length) must.add(str({ class: 'relink', at: x.at, keys: relink, where }));
    }
    // refs no key names: a bag's anonymous children (items' params, pointers' args)
    if (!valuesEqual(anonymousRefs(was!.node), anonymousRefs(x.node)))
      must.add(str({ class: 'relink', at: x.at, keys: [] }));
    if (!remarksEqual(was!.node.remarks, x.node.remarks)) must.add(str({ class: 'remark', at: x.at }));
    // the kept children's relative order
    const keptKids = (s: Seen) =>
      (s.node.children ?? [])
        .filter((k) => k.id !== undefined)
        .map(uidOf)
        .filter((k) => o.get(k)?.parent === uid && n.get(k)?.parent === uid);
    if (keptKids(was!).join() !== keptKids(x).join()) {
      const ordered = language && x.node.kind === 'seq';
      must.add(str({ class: ordered ? 'structural' : 'order', at: x.at }));
    }
  }
  for (const [uid, x] of o) {
    if (n.has(uid)) continue;
    const c = str({ class: 'structural', at: x.at, removed: true });
    removed.add(c);
    if (x.parent && kept(x.parent)) must.add(c);
  }
  return { must, removed };
}

/** Patches drawn from `seed`, each checked against the oracle; how many applied and changed. */
function property(seed: number, patches: number, options: ApplyOptions): number {
  const g = new Gen(rng(seed));
  let checked = 0;
  for (let i = 0; i < patches; i++) {
    const root: Node = { kind: 'doc', children: Ids.slice(0, 3).map((id) => g.node(id, 2, [])) };
    // links to what the tree holds, drawn once the tree is there
    const targets = nodesOf(root).map((x) => x.at);
    const linked = (x: Node): Node => {
      if (x.kind === 'item') return { ...x, params: { link: at(g.pick(targets)) } };
      if (x.kind === 'ptr') return { ...x, args: [at(g.pick(targets))] };
      const link = x.params?.link === undefined && x.id && x.kind !== 'bag' && g.r() < 0.4;
      return {
        ...x,
        ...(link ? { params: { ...x.params, link: at(g.pick(targets)) } } : {}),
        ...(x.children ? { children: x.children.map(linked) } : {}),
      };
    };
    const old = linked(root);
    const ops: Op[] = [];
    const log: Log = { keys: new Map(), rows: new Map() };
    let now = old;
    for (let k = 1 + Math.floor(g.r() * 4); k > 0; k--) {
      for (const op of g.ops(now)) {
        const r = applyPatch(now, { ops: [op] }, options);
        if (!r.ok) continue;
        if (r.changed && 'at' in op && (op.op === 'set' || op.op === 'unset' || op.op === 'set-rows')) {
          const uid = uidOf(resolveAddress(now, op.at)!);
          const site = op.where === 'custom' ? `custom:${op.key}` : op.key;
          if (op.op === 'set-rows') {
            let rows = log.rows.get(uid);
            if (!rows) log.rows.set(uid, (rows = new Set()));
            for (const row of rowsOf(op.rows as RowSet)) rows.add(row);
          } else {
            let keys = log.keys.get(uid);
            if (!keys) log.keys.set(uid, (keys = new Set()));
            keys.add(site);
          }
        }
        ops.push(op);
        now = r.root;
      }
    }
    const r = applyPatch(old, { ops }, options);
    if (!r.ok || !r.changed) continue;
    const got = classifyChanges(r.changes, options.language ? { language: options.language } : {}).map(str);
    const why = `seed ${seed}, patch ${i}: ${JSON.stringify(ops)}`;
    expect(new Set(got).size, `${why}: one entry a node, class and where`).toBe(got.length);
    const { must, removed } = oracle(old, r.root, log, !!options.language);
    // past what must be: only a removed node's old address (one moved into a removed subtree)
    for (const c of got) if (!must.has(c)) expect(removed.has(c), `${why}: ${c} [${[...must].join(' | ')}]`).toBe(true);
    for (const c of must) expect(got, why).toContain(c);
    checked++;
  }
  return checked;
}

const plain = { allowDangling: true, allowRebind: true } as const;
const typed = { ...plain, language: Lang } as const;

describe('repr/patch: change classes against an oracle that walks both roots', () => {
  it('a few seeds, without a language and with one (a reorder under a seq structural)', () => {
    for (const seed of [1, 2]) expect(property(seed, 60, plain)).toBeGreaterThan(30);
    for (const seed of [3, 4]) expect(property(seed, 60, typed)).toBeGreaterThan(30);
  });

  it('a sweep of 600 seeds, each without a language and with one', { tags: ['medium'] }, () => {
    for (let seed = 1; seed <= 600; seed++) {
      expect(property(seed, 30, plain)).toBeGreaterThan(5);
      expect(property(seed, 30, typed)).toBeGreaterThan(5);
    }
  });
});
