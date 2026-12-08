/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Change classes (_spec/README.md "Patches", Change classes): `classifyChanges` on hand-made `Changes`, its cost on
// scale.test.ts's spec (quick without the clock, heavy with it: itWithin), and a seeded
// property test against an oracle that walks both roots, with and without a language: every node carries its lineage
// in custom data (`uid`, and `gen` bumped by a replace), so the oracle knows what was made, removed, moved and kept
// without the draft. Its patches never set a ref (`link`), so a changed `link` is a rewrite.

import { readFileSync } from 'node:fs';
import { bestOf, itWithin } from '@molstar/test-harness/timing';
import { describe, expect, it } from 'vitest';
import {
  type ApplyOptions,
  applyPatch,
  type Changes,
  type ClassedChange,
  classifyChanges,
  type Op,
  patchLanguage,
  patchToNode,
} from '../../patch.js';
import { defineLanguage } from '../../schema/check.js';
import {
  type Address,
  type AddressAtom,
  address,
  hashNode,
  type Node,
  printAddress,
  type Remark,
  remarksEqual,
  resolveAddress,
  type Value,
  valuesEqual,
} from '../../tree/index.js';
import { PatchConformanceLanguage as PC } from '../conformance.js';

const none: Changes = { made: [], params: [], children: [], removed: [], moved: [] };

/** Whether `file` (in patch/) imports a value, not only types, from `from`. */
function importsValue(file: string, from: string): boolean {
  const text = readFileSync(new URL(`../${file}`, import.meta.url), 'utf8');
  for (const m of text.matchAll(/import\s+(type\s+)?\{([^}]*)\}\s+from\s+'([^']+)'/g)) {
    if (m[3] !== from || m[1]) continue;
    const names = m[2]
      .split(',')
      .map((n) => n.trim())
      .filter(Boolean);
    if (names.some((n) => !n.startsWith('type '))) return true;
  }
  return false;
}

describe('repr/patch: classifyChanges', () => {
  it('patch/classes.ts and patch/work.ts form no import cycle at run time', () => {
    expect(importsValue('classes.ts', './work.js') && importsValue('work.ts', './classes.js')).toBe(false);
    expect(importsValue('work.ts', './rows.js')).toBe(true); // the check reads a value import
  });

  it('a key only rewritten is a relink, the rest of its entry a value; a rewrite no key names a relink of none', () => {
    const classes = classifyChanges({
      ...none,
      params: [
        {
          at: ['a'],
          keys: ['c', 'link', 'n'],
          where: 'params',
          rewritten: ['link'],
          rows: [{ key: 'c', rows: { from: 0, count: 2 } }],
        },
        { at: ['a'], keys: ['see'], where: 'custom', rewritten: ['see'] },
        { at: ['f'], keys: [], where: 'params' },
      ],
    });
    expect(classes).toEqual([
      {
        class: 'value',
        at: ['a'],
        keys: ['c', 'n'],
        where: 'params',
        rows: [{ key: 'c', rows: { from: 0, count: 2 } }],
      },
      { class: 'relink', at: ['a'], keys: ['link'], where: 'params' },
      { class: 'relink', at: ['a'], keys: ['see'], where: 'custom' },
      { class: 'relink', at: ['f'], keys: [] },
    ]);
  });

  it('a move is a rename when its old parent, followed through its own moves, is its new one', () => {
    const moved = [
      { from: ['p'], to: ['q', 'p2'] },
      { from: ['p', 'x'], to: ['q', 'p2', 'y'] },
      { from: ['p', 'z'], to: ['q', 'z'] },
      { from: ['r', 's', 't'], to: ['r', 's', 'u'] },
    ];
    expect(classifyChanges({ ...none, moved }).map((c) => c.class)).toEqual([
      'reparent',
      'rename',
      'reparent',
      'rename',
    ]);
    // a parent removed (another node at its address now), or one inside a replaced node's new content: a reparent
    expect(classifyChanges({ ...none, removed: [['r', 's']], made: [['r', 's']], moved: [moved[3]] })[2].class).toBe(
      'reparent',
    );
    expect(classifyChanges({ ...none, made: [['r']], moved: [moved[3]] })[1].class).toBe('reparent');
    // the parent itself replaced: itself by lineage
    expect(classifyChanges({ ...none, made: [['r', 's']], moved: [moved[3]] })[1].class).toBe('rename');
  });

  it('a rewrite no key names is a keyless relink, also when its anchor has an entry of its own', () => {
    const root: Node = {
      kind: 'doc',
      children: [
        { kind: 'box', id: 'a', children: [{ kind: 'leaf', id: 'x' }] },
        {
          kind: 'box',
          id: 'c',
          params: { label: 'C' },
          children: [{ kind: 'item', params: { link: address('/a/x') } }],
        },
      ],
    };
    const rename = { op: 'move', at: ['a', 'x'], parent: ['a'], place: { last: true }, rename: 'w' } as const;
    const set = { op: 'set', at: ['c'], key: 'label', value: 'D' } as const;
    const relinks = (c: readonly ClassedChange[]) => c.filter((x) => x.class !== 'rename');
    const alone = applyPatch(root, { ops: [rename] });
    expect(alone.ok && relinks(classifyChanges(alone.changes))).toEqual([{ class: 'relink', at: ['c'], keys: [] }]);
    const r = applyPatch(root, { ops: [set, rename] });
    if (!r.ok || !r.inverse) throw new Error('refused');
    expect(r.changes.params).toEqual([{ at: ['c'], keys: ['label'], where: 'params', relinked: true }]);
    expect(relinks(classifyChanges(r.changes))).toEqual([
      { class: 'value', at: ['c'], keys: ['label'], where: 'params' },
      { class: 'relink', at: ['c'], keys: [] },
    ]);
    const back = applyPatch(r.root, r.inverse);
    expect(back.ok && relinks(classifyChanges(back.changes))).toEqual([
      { class: 'value', at: ['c'], keys: ['label'], where: 'params' },
      { class: 'relink', at: ['c'], keys: [] },
    ]);
  });

  it("a removed node's structural entry says so; a node replaced and moved is one structural entry with `was`", () => {
    const root: Node = {
      kind: 'doc',
      children: [
        { kind: 'box', id: 'a', children: [{ kind: 'leaf', id: 'x' }] },
        { kind: 'box', id: 'b' },
      ],
    };
    const again = applyPatch(root, {
      ops: [
        { op: 'remove', at: ['a', 'x'] },
        { op: 'insert', parent: ['a'], place: { last: true }, node: { kind: 'leaf', id: 'x', params: { label: 'n' } } },
      ],
    });
    expect(again.ok && classifyChanges(again.changes)).toEqual([
      { class: 'structural', at: ['a', 'x'] },
      { class: 'structural', at: ['a', 'x'], removed: true },
    ]);
    const moved = applyPatch(root, {
      ops: [
        { op: 'replace', at: ['a', 'x'], node: { kind: 'leaf', id: 'x', params: { label: 'r' } } },
        { op: 'move', at: ['a', 'x'], parent: ['b'], place: { last: true }, rename: 'y' },
      ],
    });
    expect(moved.ok && classifyChanges(moved.changes)).toEqual([
      { class: 'structural', at: ['b', 'y'], was: ['a', 'x'] },
    ]);
  });

  it('a rename inside a parent moved into a made node is a rename, and its inverse the same', () => {
    const root: Node = { kind: 'doc', children: [{ kind: 'box', id: 'a', children: [{ kind: 'leaf', id: 'x' }] }] };
    const r = applyPatch(root, {
      ops: [
        { op: 'insert', parent: [], place: { last: true }, node: { kind: 'box', id: 'q' } },
        { op: 'move', at: ['a'], parent: ['q'], place: { last: true } },
        { op: 'move', at: ['q', 'a', 'x'], parent: ['q', 'a'], place: { last: true }, rename: 'w' },
      ],
    });
    if (!r.ok || !r.inverse) throw new Error('refused');
    const moves = (c: readonly ClassedChange[]) =>
      c.filter((x) => x.was).map((x) => `${x.class} ${printAddress(x.at)} ${printAddress(x.was!)}`);
    expect(moves(classifyChanges(r.changes))).toEqual(['reparent /q/a /a', 'rename /q/a/w /a/x']);
    const back = applyPatch(r.root, r.inverse);
    expect(back.ok && moves(classifyChanges(back.changes))).toEqual(['reparent /a /q/a', 'rename /a/x /q/a/w']);
  });

  it('a reorder is order, structural under a kind the language declares ordered; remarks once a node', () => {
    const changes: Changes = {
      ...none,
      reordered: [
        { at: ['s'], kind: 'seq' },
        { at: ['b'], kind: 'box' },
      ],
      remarks: [{ at: ['b'] }, { at: ['b'], path: ['params', 'n'] }, { at: [] }],
    };
    const classes = (c: readonly ClassedChange[]) => c.map((x) => `${x.class} ${printAddress(x.at)}`);
    expect(classes(classifyChanges(changes))).toEqual(['order /s', 'order /b', 'remark /b', 'remark /']);
    expect(classes(classifyChanges(changes, { language: Ordered }))).toEqual([
      'structural /s',
      'order /b',
      'remark /b',
      'remark /',
    ]);
  });
});

describe('repr/patch: what classifyChanges costs', () => {
  // scale.test.ts's p53-size spec: data, 12 boxes of 25 leaves; views, 10 boxes of 15 leaves naming the data; a story
  // of 30 stored patches of 4 ops each
  function spec(): Node {
    const data = Array.from({ length: 12 }, (_, i) => ({
      kind: 'box',
      id: `d${i}`,
      children: Array.from({ length: 25 }, (_, j) => ({
        kind: 'leaf',
        id: `f${j}`,
        params: { link: `/data/d${i}/f0` },
      })),
    }));
    const views = Array.from({ length: 10 }, (_, i) => ({
      kind: 'box',
      id: `v${i}`,
      params: { link: `/data/d${i}`, links: [`/data/d${i}/f1`, `/data/d${(i + 1) % 12}`] },
      children: Array.from({ length: 15 }, (_, j) => ({
        kind: 'leaf',
        id: `t${j}`,
        params: { link: `/data/d${i}/f${j}` },
      })),
    }));
    const story = Array.from({ length: 30 }, (_, i) => {
      const v = `v${i % 10}`;
      const w = `v${(i + 3) % 10}`;
      const ops: Op[] = [
        { op: 'set', at: ['views', v, 't0'], key: 'link', value: `/data/d${i % 12}/f${i % 25}` },
        { op: 'move', at: ['views', v, 't1'], parent: ['views', v], place: { last: true }, rename: `r${i}` },
        {
          op: 'insert',
          parent: ['views', w],
          place: { last: true },
          node: { kind: 'leaf', id: `n${i}`, params: { link: `/data/d${(i + 5) % 12}/f3` } },
        },
        { op: 'set', at: ['views', w, `n${i}`], key: 'link', value: `/data/d${(i + 7) % 12}` },
      ];
      return { kind: 'box', id: `s${i}`, params: { step: patchToNode({ ops }) } };
    });
    return {
      kind: 'doc',
      children: [
        { kind: 'box', id: 'data', children: data },
        { kind: 'box', id: 'views', children: views },
        { kind: 'box', id: 'story', children: story },
      ],
    };
  }

  itWithin('10 renames and 10 reorders: under 0.1 ms', (within) => {
    const root = spec();
    hashNode(root);
    const ops: Op[] = [
      // reorders: f20 first; renames: f10 to h, in place
      ...Array.from(
        { length: 10 },
        (_, i) =>
          ({ op: 'move', at: ['data', `d${i}`, 'f20'], parent: ['data', `d${i}`], place: { after: null } }) as Op,
      ),
      ...Array.from(
        { length: 10 },
        (_, i) =>
          ({
            op: 'move',
            at: ['data', `d${i}`, 'f10'],
            parent: ['data', `d${i}`],
            place: { after: 'f9' },
            rename: `h${i}`,
          }) as Op,
      ),
    ];
    const options = {
      language: PC,
      validate: { languages: (id: string) => (id === 'pc.patch' ? patchLanguage(PC) : undefined) },
      allowDangling: true,
      allowRebind: true,
    };
    const r = applyPatch(root, { ops }, options);
    expect(r.ok).toBe(true);
    if (!r.ok) return;
    const count = (c: readonly ClassedChange[], k: string) => c.filter((x) => x.class === k).length;
    for (let i = 0; i < 20; i++) classifyChanges(r.changes, { language: PC }); // warm
    const classes = bestOf(within, 0.1, () => classifyChanges(r.changes, { language: PC }));
    expect(count(classes, 'rename')).toBe(10);
    expect(count(classes, 'order')).toBe(10);
    // the views' leaves naming each f10, and the story's steps naming them, follow
    expect(count(classes, 'relink')).toBeGreaterThanOrEqual(10);
    expect(classes.length).toBe(count(classes, 'rename') + count(classes, 'order') + count(classes, 'relink'));
  });
});

// The oracle's language: boxes and seqs (ordered) of leaves, a label, a ref, a column
const params = {
  label: { type: 'string', doc: 'A label.' },
  link: { type: 'ref', doc: 'A ref, never set by the patches.' },
  cols: { type: 'column', of: 'float32', doc: 'A column.' },
} as const;
const Ordered = defineLanguage({
  id: 'oc',
  version: '1.0.0',
  root: 'doc',
  doc: 'Change classes against an oracle.',
  kinds: {
    doc: { doc: 'The root.', parents: [] },
    box: { doc: 'A set of children.', parents: ['doc', 'box', 'seq'], ids: 'required', params },
    seq: { doc: 'An ordered list.', parents: ['doc', 'box', 'seq'], ids: 'required', ordered: true, params },
    leaf: { doc: 'A leaf.', parents: ['box', 'seq'], ids: 'required', params },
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

/** Every addressed node of a root, with its address. */
function nodesOf(root: Node): { node: Node; at: Address }[] {
  const out: { node: Node; at: Address }[] = [];
  const walk = (n: Node, at: Address) => {
    out.push({ node: n, at });
    for (const c of n.children ?? []) if (c.id !== undefined) walk(c, [...at, c.id]);
  };
  walk(root, []);
  return out;
}

class Gen {
  private uid = 0;
  constructor(readonly r: () => number) {}
  pick<T>(xs: readonly T[]): T {
    return xs[Math.floor(this.r() * xs.length)];
  }
  /** A fresh node: a leaf, or a box or seq of up to `depth` levels, each with its lineage. */
  node(id: string, depth: number, links: readonly Address[], uid = `u${this.uid++}`, gen = 0): Node {
    const kind = depth <= 0 ? 'leaf' : this.pick(['leaf', 'box', 'seq', 'box']);
    const p: Record<string, Value> = {};
    if (this.r() < 0.5) p.label = this.pick(['p', 'q']);
    if (links.length && this.r() < 0.5) p.link = address(printAddress(this.pick(links)));
    if (this.r() < 0.3) p.cols = Float32Array.of(1, 2, 3, 4);
    const n: Node = { kind, id, ...(Object.keys(p).length ? { params: p } : {}), custom: { uid, gen } };
    if (kind === 'leaf') return n;
    const ids = Ids.filter(() => this.r() < 0.5);
    return { ...n, children: ids.map((c) => this.node(c, depth - 1, links)) };
  }
  /** One op on `root`, or undefined when what it drew does not fit. */
  op(root: Node): Op | undefined {
    const all = nodesOf(root);
    const nodes = all.filter((n) => n.at.length);
    if (!nodes.length) return undefined;
    const containers = all.filter((n) => n.node.kind !== 'leaf');
    const { node, at } = this.pick(nodes);
    const links = all.map((n) => n.at);
    const place = () => (this.r() < 0.3 ? { last: true as const } : { after: null });
    const roll = this.r();
    if (roll < 0.15) return { op: 'set', at, key: 'label', value: this.pick(['p', 'q', 'r']) };
    if (roll < 0.2) return { op: 'unset', at, key: 'label' };
    if (roll < 0.27) {
      if (!node.params?.cols) return undefined;
      return {
        op: 'set-rows',
        at,
        key: 'cols',
        rows: { from: Math.floor(this.r() * 4), count: 1 },
        values: Float32Array.of(this.pick([1, 9])),
      };
    }
    if (roll < 0.37) {
      const p = this.pick(containers);
      return { op: 'insert', parent: p.at, place: place(), node: this.node(this.pick(Ids), 1, links) };
    }
    if (roll < 0.45) return { op: 'remove', at };
    if (roll < 0.75) {
      const p =
        this.r() < 0.4 ? all.find((n) => printAddress(n.at) === printAddress(at.slice(0, -1)))! : this.pick(containers);
      const kids = (p.node.children ?? []).filter((c) => c !== node);
      const where = this.r() < 0.4 || !kids.length ? place() : { after: this.pick(kids).id! };
      return { op: 'move', at, parent: p.at, place: where, ...(this.r() < 0.4 ? { rename: this.pick(Ids) } : {}) };
    }
    if (roll < 0.85) {
      const { uid, gen } = node.custom as { uid: string; gen: number };
      return { op: 'replace', at, node: this.node(node.id!, 1, links, uid, gen + 1) };
    }
    const remarks: Remark[] = this.r() < 0.3 ? [] : [{ type: 'comment', text: this.pick(['x', 'y']), at: 'head' }];
    return { op: 'remark', at: this.r() < 0.2 ? [] : at, remarks };
  }
}

interface Seen {
  readonly node: Node;
  readonly at: Address;
  readonly parent: string | undefined;
  readonly gen: number;
}

/** The nodes of a root by uid (the root's `root`). */
function lineage(root: Node): Map<string, Seen> {
  const out = new Map<string, Seen>();
  const walk = (n: Node, at: Address, parent: string | undefined) => {
    const c = n.custom as { uid?: string; gen?: number } | undefined;
    const uid = c?.uid ?? 'root';
    out.set(uid, { node: n, at, parent, gen: c?.gen ?? 0 });
    for (const k of n.children ?? []) walk(k, [...at, k.id!], uid);
  };
  walk(root, [], undefined);
  return out;
}

const str = (c: ClassedChange) =>
  [c.class, printAddress(c.at), c.was ? printAddress(c.was) : '', c.where ?? '', (c.keys ?? []).join(',')].join(' ') +
  (c.removed ? ' removed' : '');

/** The classes from both roots: what must be there, and the removed entries that may be (a node moved into a removed one). */
function oracle(before: Node, after: Node, language: boolean): { must: Set<string>; removed: Set<string> } {
  const o = lineage(before);
  const n = lineage(after);
  const must = new Set<string>();
  const removed = new Set<string>();
  const kept = (uid: string) => o.has(uid) && n.has(uid) && o.get(uid)!.gen === n.get(uid)!.gen;
  for (const [uid, x] of n) {
    const was = o.get(uid);
    const moves = !!was && !!was.parent && !!x.parent && (was.parent !== x.parent || was.node.id !== x.node.id);
    if (!kept(uid) && x.parent && kept(x.parent)) {
      // replaced and moved: one structural entry with where it was
      must.add(`structural ${printAddress(x.at)} ${moves ? printAddress(was!.at) : ''}  `);
      continue;
    }
    if (moves) {
      const k = was!.parent !== x.parent ? 'reparent' : 'rename';
      must.add(`${k} ${printAddress(x.at)} ${printAddress(was!.at)}  `);
    }
    if (!kept(uid)) continue;
    const value: string[] = (['label', 'cols'] as const).filter(
      (k) => !valuesEqual(was!.node.params?.[k], x.node.params?.[k]),
    );
    const link = x.node.params?.link as AddressAtom | undefined;
    if (!valuesEqual(was!.node.params?.link, link)) {
      // a rewritten ref that names no node now (its target removed after the move) is a value change
      if (link && !resolveAddress(after, link.pattern.segments as Address)) value.push('link');
      else must.add(`relink ${printAddress(x.at)}  params link`);
    }
    if (value.length) must.add(`value ${printAddress(x.at)}  params ${value.sort().join(',')}`);
    if (!remarksEqual(was!.node.remarks, x.node.remarks)) must.add(`remark ${printAddress(x.at)}   `);
    // the kept children's relative order
    const keptKids = (s: Seen) =>
      (s.node.children ?? [])
        .map((k) => (k.custom as { uid: string }).uid)
        .filter((k) => o.get(k)?.parent === uid && n.get(k)?.parent === uid);
    if (keptKids(was!).join() !== keptKids(x).join()) {
      const ordered = language && x.node.kind === 'seq';
      must.add(`${ordered ? 'structural' : 'order'} ${printAddress(x.at)}   `);
    }
  }
  for (const [uid, x] of o) {
    if (n.has(uid)) continue;
    removed.add(`structural ${printAddress(x.at)}    removed`);
    if (x.parent && kept(x.parent)) must.add(`structural ${printAddress(x.at)}    removed`);
  }
  return { must, removed };
}

function property(seed: number, patches: number, options: ApplyOptions): number {
  const g = new Gen(rng(seed));
  let checked = 0;
  for (let i = 0; i < patches; i++) {
    const root: Node = { kind: 'doc', children: Ids.slice(0, 3).map((id) => g.node(id, 2, [])) };
    // links to what the tree holds, drawn once the tree is there
    const targets = nodesOf(root).map((x) => x.at);
    const linked = (x: Node): Node => ({
      ...x,
      ...(x.params?.link === undefined && x.id && g.r() < 0.4
        ? { params: { ...x.params, link: address(printAddress(g.pick(targets))) } }
        : {}),
      ...(x.children ? { children: x.children.map(linked) } : {}),
    });
    const old = linked(root);
    const ops: Op[] = [];
    let now = old;
    for (let k = 1 + Math.floor(g.r() * 6); k > 0; k--) {
      const op = g.op(now);
      if (!op) continue;
      const r = applyPatch(now, { ops: [op] }, options);
      if (!r.ok) continue;
      ops.push(op);
      now = r.root;
    }
    const r = applyPatch(old, { ops }, options);
    if (!r.ok || !r.changed) continue;
    const got = classifyChanges(r.changes, options.language ? { language: options.language } : {}).map(str);
    const why = `seed ${seed}, patch ${i}: ${JSON.stringify(ops)}`;
    // one entry a node and class: an address twice only for two nodes, one removed (the old root's) and one made or
    // reordered at the same address of the new root
    const twice = got.filter((c, j) => got.indexOf(c) !== j);
    expect(twice.every((c) => c.startsWith('structural ')) && new Set(twice).size === twice.length, why).toBe(true);
    const { must, removed } = oracle(old, r.root, !!options.language);
    // past what must be: only a removed node's old address (one moved into a removed subtree)
    for (const c of got) if (!must.has(c)) expect(removed.has(c), `${why}: ${c}`).toBe(true);
    for (const c of must) expect(got, why).toContain(c);
    checked++;
  }
  return checked;
}

describe('repr/patch: change classes against an oracle that walks both roots', () => {
  const opts = { allowDangling: true, allowRebind: true } as const;
  it('without a language', () => {
    for (const seed of [1, 2, 3]) expect(property(seed, 150, opts)).toBeGreaterThan(80);
  });
  it('with a language: a reorder under a seq is structural', () => {
    for (const seed of [4, 5, 6]) expect(property(seed, 150, { ...opts, language: Ordered })).toBeGreaterThan(80);
  });
});
