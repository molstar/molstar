/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Index places and `child` as a tree (_spec/patches.md "Patches", The patch as a tree): `:index i` and `:child i`
// round trip through the codecs, are valid in the patch language, and a malformed one is `repr.patch.op` at its path.

import { describe, expect, it } from 'vitest';
import { parseJson, printJson } from '../../codecs/json/index.js';
import { parseSexpr, printSexpr } from '../../codecs/sexpr/index.js';
import { AnyPatchLanguage, type Patch, patchFromNode, patchLanguage, patchToNode } from '../../patch.js';
import { validate } from '../../schema/index.js';
import type { Node } from '../../tree/index.js';
import { PatchConformanceLanguage as PC } from '../conformance.js';

const item = (params?: Node['params']): Node => ({ kind: 'item', ...(params ? { params } : {}) });

describe('repr/patch: index places and child as a tree', () => {
  const patch: Patch = {
    ops: [
      { op: 'insert', parent: ['g'], place: { index: 0 }, node: item() },
      { op: 'insert', parent: ['g'], place: { index: 3 }, node: { kind: 'item', id: 'n' } },
      { op: 'remove', at: ['g'], child: 1 },
      { op: 'move', at: ['g'], child: 0, parent: ['h'], place: { index: 2 } },
      { op: 'move', at: ['g'], child: 2, parent: ['g'], place: { after: null }, rename: 'r' },
      { op: 'move', at: ['g', 'n'], parent: ['g'], place: { index: 0 } },
    ],
  };

  it('round-trips through patchToNode, the codecs and patchFromNode', () => {
    const node = patchToNode(patch);
    const text = printSexpr(node);
    expect(text).toContain('(insert :parent /g :index 0 :node (item))');
    expect(text).toContain('(remove :at /g :child 1)');
    expect(text).toContain('(move :at /g :child 0 :parent /h :index 2)');
    expect(patchFromNode(parseSexpr(text).node!).patch).toEqual(patch);
    expect(patchFromNode(parseJson(printJson(node)).node!).patch).toEqual(patch);
  });

  it('is valid in its patch language: index and child integers from 0', () => {
    const languages = (id: string) => (id === 'pc' ? PC : undefined);
    expect(validate(patchLanguage(PC), patchToNode(patch), { languages })).toEqual([]);
    expect(validate(AnyPatchLanguage, patchToNode(patch))).toEqual([]);
    const bad = patchToNode({ ops: [{ op: 'remove', at: ['g'], child: -1 }] });
    expect(validate(AnyPatchLanguage, bad).map((i) => i.path)).toEqual([['children', 0, 'params', 'child']]);
  });

  it('refuses an index or a child not an integer from 0, and an index beside another place', () => {
    const r = patchFromNode({
      kind: 'patch',
      children: [
        { kind: 'insert', params: { parent: '/g', index: -1, node: item() } },
        { kind: 'insert', params: { parent: '/g', index: 1.5, node: item() } },
        { kind: 'insert', params: { parent: '/g', index: 0, last: true, node: item() } },
        { kind: 'move', params: { at: '/g', parent: '/g', index: 0, after: 'x' } },
        { kind: 'remove', params: { at: '/g', child: 'x' } },
        { kind: 'move', params: { at: '/g', child: -2, parent: '/g', first: true } },
        { kind: 'insert', params: { parent: '/g', index: 0, node: item() } },
      ],
    });
    expect(r.patch).toBeUndefined();
    expect(r.issues.map((i) => [i.code, i.path])).toEqual([
      ['repr.patch.op', ['children', 0, 'params', 'index']],
      ['repr.patch.op', ['children', 1, 'params', 'index']],
      ['repr.patch.op', ['children', 2, 'params']],
      ['repr.patch.op', ['children', 3, 'params']],
      ['repr.patch.op', ['children', 4, 'params', 'child']],
      ['repr.patch.op', ['children', 5, 'params', 'child']],
    ]);
  });
});
