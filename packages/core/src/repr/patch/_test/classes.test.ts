/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Change classes (_spec/patches.md "Patches", Change classes): `classifyChanges` on hand-made `Changes` and on the op
// sequences that once misclassed, and its cost on scale.test.ts's spec (quick without the clock, heavy with it:
// itWithin); the seeded property test against an oracle that walks both roots is classes-oracle.test.ts.

import { readFileSync } from 'node:fs';
import { bestOf, itWithin } from '@molstar/test-harness/timing';
import { describe, expect, it } from 'vitest';
import {
  applyPatch,
  type Changes,
  type ClassedChange,
  classifyChanges,
  type Op,
  patchLanguage,
  patchToNode,
} from '../../patch.js';
import { defineLanguage } from '../../schema/check.js';
import { address, hashNode, type Node, printAddress } from '../../tree/index.js';
import { PatchConformanceLanguage as PC } from '../conformance.js';

const none: Changes = { made: [], params: [], children: [], removed: [], moved: [] };

/** A language with an ordered kind (`seq`) beside a plain one (`box`). */
const Ordered = defineLanguage({
  id: 'oc',
  version: '1.0.0',
  root: 'doc',
  doc: 'An ordered kind.',
  kinds: {
    doc: { doc: 'The root.', parents: [] },
    box: { doc: 'A set of children.', parents: ['doc', 'box', 'seq'], ids: 'required' },
    seq: { doc: 'An ordered list.', parents: ['doc', 'box', 'seq'], ids: 'required', ordered: true },
  },
});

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
