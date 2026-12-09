/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { parseSexpr, printSexpr } from '../../codecs/sexpr/index.js';
import { applyPatch, type Patch, type PatchResult, patchFromNode, patchToNode } from '../../patch.js';
import { hashNode, type Node } from '../../tree/index.js';
import { checkPatches, type PatchCase, PatchCases, PatchConformanceLanguage } from '../conformance.js';

describe('repr/patch: the conformance suite', () => {
  it('applyPatch holds every case, and every inverse gives the root back', () => {
    expect(checkPatches(applyPatch)).toEqual([]);
    expect(PatchCases.length).toBeGreaterThan(50);
  });

  it('finds an apply that refuses nothing, or loses the inverse', () => {
    const lenient = (...args: Parameters<typeof applyPatch>): PatchResult => {
      const r = applyPatch(...args);
      return r.ok
        ? r
        : {
            ok: true,
            changed: false,
            root: args[0],
            revision: hashNode(args[0]),
            changes: { made: [], params: [], children: [], removed: [], moved: [] },
            issues: [],
          };
    };
    expect(checkPatches(lenient).length).toBeGreaterThan(20);
    const noInverse = (...args: Parameters<typeof applyPatch>): PatchResult => {
      const r = applyPatch(...args);
      return r.ok ? { ...r, inverse: undefined } : r;
    };
    expect(checkPatches(noInverse).some((f) => /no inverse/.test(f))).toBe(true);
  });
});

describe('repr/patch: operator forms', () => {
  const root: Node = { kind: 'doc', children: [{ kind: 'box', id: 'a', params: { label: 'A' } }] };
  const no = (name: string, patch: PatchCase['patch']): PatchCase => ({
    name,
    root,
    patch,
    expect: { ok: false, codes: ['repr.patch.op'] },
  });

  it('never inserts or replaces with an operator node: a value, never a child', () => {
    const cases = [
      no('an operator node inserted', {
        ops: [{ op: 'insert', parent: ['a'], place: { last: true }, node: { kind: '>', args: [1, 2] } }],
      }),
      no('an operator node with an id inserted', {
        ops: [{ op: 'insert', parent: [], place: { last: true }, node: { kind: '?', id: 'q' } }],
      }),
      no('a node replaced by an operator node', {
        ops: [{ op: 'replace', at: ['a'], node: { kind: '=', id: 'a', args: [1] } }],
      }),
      no('the root replaced by an operator node', { ops: [{ op: 'replace', at: [], node: { kind: '?' } }] }),
    ];
    expect(checkPatches(applyPatch, cases)).toEqual([]);
  });

  it('sets a param holding an operator form, and its inverse gives the root back', () => {
    const test: Node = {
      kind: '->',
      args: [
        { kind: '>', args: [{ kind: '?' }, 60] },
        { kind: '*', args: [2, 'r'] },
      ],
    };
    const set = (value: Node): Patch => ({ ops: [{ op: 'set', at: ['a'], key: 'extra', value }] });
    const at = (extra?: Node): Node => ({
      kind: 'doc',
      children: [{ kind: 'box', id: 'a', params: { label: 'A', ...(extra ? { extra } : {}) } }],
    });
    const ok = (name: string, patch: Patch, from: Node, to: Node, language: boolean): PatchCase => ({
      name,
      root: from,
      patch,
      ...(language ? { options: { language: PatchConformanceLanguage } } : {}),
      expect: { ok: true, root: to },
    });
    const other: Node = { kind: '/', args: ['/a', '/b'] };
    const cases = [true, false].flatMap((language) => [
      ok('an operator form set', set(test), at(), at(test), language),
      ok('an operator form set over another', set(other), at(test), at(other), language),
    ]);
    expect(checkPatches(applyPatch, cases)).toEqual([]);
    // the patch as a tree, through its text: the form stays a value of the op
    const node = patchToNode(set(test));
    const back = patchFromNode(parseSexpr(printSexpr(node)).node!);
    expect(back.patch).toEqual(set(test));
  });
});
