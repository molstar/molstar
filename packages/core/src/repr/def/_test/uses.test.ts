/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The uses a def's edit reaches (_spec/definitions.md "Expansion", The uses a def's edit reaches; _spec/patches.md
// "Patches", Change classes): transitively through nested uses, chains and slots, bounded by `maxNesting`; change
// classes stay read from `Changes` alone, at the def's address, and a holder maps them to the instances by `usesOf`.
// The expected lists are written out by hand from the tree.

import { describe, expect, it } from 'vitest';
import { applyPatch, classifyChanges } from '../../patch.js';
import { doc, Lab, n, set, use } from '../../schema/_test/defs-fixtures.js';
import { normalize } from '../../schema/index.js';
import { type Address, type Node, resolveAddress } from '../../tree/index.js';
import { expand, usesOf } from '../index.js';

const op = (kind: string, params: Record<string, unknown>) => n(kind, undefined, params as never);
const text = (xs: readonly Address[]) => xs.map((a) => `/${a.join('/')}`);

/** d0; d1 nests a use of d0; d2's body root is a use of d1 (a chain); d3 inserts a use of d0 by an override. */
const tree: Node = normalize(
  Lab,
  doc(
    [
      n('def', 'd0', undefined, n('group', 'r', undefined, n('leaf', 'a', { radius: 1 }))),
      n('def', 'd1', undefined, n('group', 'r', undefined, use('u', 'd0'))),
      n('def', 'd2', undefined, use('r', 'd1')),
      n(
        'def',
        'd3',
        undefined,
        n(
          'group',
          'r',
          undefined,
          use('v', 'd2', { set: set(op('insert', { parent: '.', last: true, node: use('w', 'd0') })) }),
        ),
      ),
      n('def', 'other', undefined, n('group', 'r')),
    ],
    n('group', 'host', undefined, use('a', 'd0'), use('b', 'd2'), use('c', 'other'), use('e', '../../defs/d3')),
    n('group', 'slot', { look: use(undefined, 'd1') }),
  ),
);

describe('repr/def: usesOf', () => {
  it('gives the uses an edit of a def reaches, transitively, each once; a use in a slot by its holder', () => {
    expect(text(usesOf(Lab, tree, ['defs', 'd0']))).toEqual([
      '/defs/d1/r/u',
      '/defs/d3/r/v', // its override inserts a use of d0: by the use that holds it
      '/host/a',
      '/defs/d2/r',
      '/slot',
      '/host/e',
      '/host/b',
    ]);
    expect(text(usesOf(Lab, tree, ['defs', 'd2']))).toEqual(['/defs/d3/r/v', '/host/b', '/host/e']);
    expect(text(usesOf(Lab, tree, ['defs', 'other']))).toEqual(['/host/c']);
    expect(usesOf(Lab, tree, ['defs', 'nope'])).toEqual([]);
  });

  it('gives a use under an id-less node by its nearest addressed ancestor, in a body too', () => {
    const t = normalize(
      Lab,
      doc(
        [
          n('def', 'd0', undefined, n('group', 'r', undefined, n('leaf', 'a', { radius: 1 }))),
          n('def', 'd1', undefined, n('group', 'r', undefined, n('group', undefined, undefined, use('u', 'd0')))),
        ],
        n('group', 'k', undefined, n('group', undefined, undefined, use('x', 'd0'), use(undefined, 'd1'))),
      ),
    );
    expect(text(usesOf(Lab, t, ['defs', 'd0']))).toEqual(['/defs/d1/r', '/k']);
    expect(text(usesOf(Lab, t, ['defs', 'd1']))).toEqual(['/k']);
  });

  it('is bounded by maxNesting levels', () => {
    expect(text(usesOf(Lab, tree, ['defs', 'd0'], { maxNesting: 1 }))).toEqual([
      '/defs/d1/r/u',
      '/defs/d3/r/v',
      '/host/a',
    ]);
  });
});

describe('repr/def: change classes mapped to instances', () => {
  it('classes an edit inside a def at its address from Changes alone; usesOf maps it to the instances', () => {
    const r = applyPatch(
      tree,
      { ops: [{ op: 'set', at: ['defs', 'd0', 'r', 'a'], key: 'radius', value: 5 }] },
      { language: Lab },
    );
    expect(r.ok).toBe(true);
    if (!r.ok) return;
    const classes = classifyChanges(r.changes, { language: Lab });
    expect(classes).toEqual([{ class: 'value', at: ['defs', 'd0', 'r', 'a'], keys: ['radius'], where: 'params' }]);
    // the holder: the def above the change, then its uses; each instance there is recomputed
    const def = classes[0].at.slice(0, 2);
    const uses = usesOf(Lab, r.root, def);
    const derived = expand(Lab, r.root).root!;
    const top = uses.filter((u) => !u.includes('defs'));
    expect(text(top)).toEqual(['/host/a', '/slot', '/host/e', '/host/b']);
    expect(resolveAddress(derived, ['host', 'a', 'a'])!.params?.radius).toBe(5);
    expect(resolveAddress(derived, ['host', 'b', 'u', 'a'])!.params?.radius).toBe(5);
    expect(resolveAddress(derived, ['host', 'e', 'v', 'w', 'a'])!.params?.radius).toBe(5);
    expect(resolveAddress(derived, ['host', 'c'])!.children).toBeUndefined();
  });

  it('keeps a use’s hash when its def changes: a holder keys on the derived subtree, which moves', () => {
    const r = applyPatch(
      tree,
      { ops: [{ op: 'set', at: ['defs', 'd0', 'r', 'a'], key: 'radius', value: 5 }] },
      { language: Lab },
    );
    if (!r.ok) throw new Error('refused');
    const at = (root: Node, p: string) => resolveAddress(root, p.split('/'))!;
    expect(at(r.root, 'host/a')).toBe(at(tree, 'host/a'));
    const before = expand(Lab, tree).root!;
    const after = expand(Lab, r.root).root!;
    expect(at(after, 'host/a')).not.toEqual(at(before, 'host/a'));
  });
});
