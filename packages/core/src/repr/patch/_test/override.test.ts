/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The override patch language (_spec/patches.md "Patches", Eight ops): `patchLanguage(l, { override: true })` is the
// object `schema` memoizes, a patch target; an override read and applied with `at` and `parent` from the instance's
// root, an exposed step resolved to its ids before the op applies, a malformed address `repr.patch.op` as validation
// says it; the codecs resolve `<id>.override` with no registration.

import { describe, expect, it } from 'vitest';
import { toJson } from '../../codecs/json/json.js';
import { parseSexpr, printSexpr } from '../../codecs/sexpr/index.js';
import { patchLanguage } from '../../patch.js';
import { normalize, validate } from '../../schema/index.js';
import { overrideLanguage } from '../../schema/ops.js';
import { doc, Lab, n, set, use } from '../../schema/_test/defs-fixtures.js';
import { address, hashNode, type Node, revisionOf } from '../../tree/index.js';
import { overrideFromNode, patchTarget } from '../language.js';
import { applyOverride } from '../override.js';

const op = (kind: string, params: Record<string, unknown>) => n(kind, undefined, params as never);
/** An instance: a group with children a (a leaf), c (a group of d and f). */
const instance = (): Node =>
  normalize(
    Lab,
    n(
      'group',
      'u',
      { color: 'red' },
      n('leaf', 'a', { radius: 1 }),
      n('group', 'c', undefined, n('leaf', 'd', { radius: 1, label: 'x' }), n('leaf', 'f', { radius: 1 })),
    ),
  );
/** `tip` names ./c/d from the root; any other name nothing. */
const exposed = (prefix: readonly string[], name: string) =>
  !prefix.length && name === 'tip' ? ['c', 'd'] : undefined;
const apply = (...ops: Node[]) => applyOverride(Lab, instance(), set(...ops), { exposed });
const codes = (r: { issues: readonly { code: string; path?: readonly (string | number)[] }[] }) =>
  r.issues.map((i) => `${i.code} ${(i.path ?? []).join('.')}`);

describe('repr/patch: the override patch language', () => {
  it('is the object schema memoizes, a patch target of its language', () => {
    const o = patchLanguage(Lab, { override: true });
    expect(o).toBe(overrideLanguage(Lab));
    expect(o.id).toBe('lab.override');
    expect(patchLanguage(Lab, { override: true })).toBe(o);
    expect(patchTarget(o)).toEqual({ target: Lab, override: true });
    expect(patchTarget(patchLanguage(Lab))).toEqual({ target: Lab });
    expect(o.kinds.patch.params).toBeUndefined(); // no base or result
  });

  it('applies each op from the instance’s root, an exposed step resolved to its ids first', () => {
    const cases: [Node, (r: Node) => unknown, unknown][] = [
      [op('set', { at: '.', key: 'color', value: 'blue' }), (r) => r.params?.color, 'blue'],
      [op('unset', { at: '.', key: 'color' }), (r) => r.params?.color, undefined],
      [op('set', { at: './a', key: 'radius', value: 2 }), (r) => r.children![0].params?.radius, 2],
      [
        op('set', { at: './(exposed tip)', key: 'label', value: 't' }),
        (r) => r.children![1].children![0].params?.label,
        't',
      ],
      [op('unset', { at: './(exposed tip)', key: 'label' }), (r) => r.children![1].children![0].params, { radius: 1 }],
      [
        op('insert', { parent: './c', after: 'd', node: n('leaf', 'e', { radius: 3 }) }),
        (r) => r.children![1].children!.map((c) => c.id),
        ['d', 'e', 'f'],
      ],
      [
        op('insert', { parent: '.', first: true, node: n('group', 'z') }),
        (r) => r.children!.map((c) => c.id),
        ['z', 'a', 'c'],
      ],
      [op('remove', { at: './(exposed tip)' }), (r) => r.children![1].children!.map((c) => c.id), ['f']],
      [
        op('move', { at: './c/f', parent: '.', last: true, rename: 'g' }),
        (r) => r.children!.map((c) => c.id),
        ['a', 'c', 'g'],
      ],
      [op('replace', { at: './a', node: n('leaf', 'a', { radius: 5 }) }), (r) => r.children![0].params?.radius, 5],
      [
        op('remark', { at: './a', remarks: [{ type: 'note', text: 'hi', at: 'head' }] }),
        (r) => r.children![0].remarks?.[0].text,
        'hi',
      ],
    ];
    for (const [o, read, want] of cases) {
      const r = apply(o);
      expect(r.ok, JSON.stringify(o)).toBe(true);
      if (r.ok) expect(read(r.root), JSON.stringify(o)).toEqual(want);
    }
  });

  it('applies all or nothing, the ops in order: a later op names what an earlier one inserted', () => {
    const r = apply(
      op('insert', { parent: '.', last: true, node: n('group', 'z') }),
      op('insert', { parent: './z', last: true, node: n('leaf', 'y', { radius: 1 }) }),
    );
    expect(r.ok && r.root.children![2].children![0].id).toBe('y');
    const no = apply(op('set', { at: './a', key: 'radius', value: 2 }), op('remove', { at: './zz' }));
    expect(no.ok).toBe(false);
    expect(codes(no)).toEqual(['repr.patch.target children.1.params.at']);
  });

  it('is read and applied inside core: repr/patch exports patchLanguage, not the reader or applyOverride', async () => {
    const api = await import('../../patch.js');
    expect(Object.keys(api)).toContain('patchLanguage');
    for (const name of ['applyOverride', 'overrideFromNode']) expect(Object.keys(api)).not.toContain(name);
  });

  it('refuses a malformed address as validation does: repr.patch.op at its path', () => {
    const wrong = [
      op('set', { at: '/a', key: 'radius', value: 2 }),
      op('set', { at: '../a', key: 'radius', value: 2 }),
      op('set', { at: './*', key: 'radius', value: 2 }),
      op('set', { at: './(group :id c)', key: 'radius', value: 2 }),
      op('set', { at: './(exposed tip)/x', key: 'radius', value: 2 }),
      op('set', { at: './(exposed)', key: 'radius', value: 2 }),
      op('insert', { parent: '..', last: true, node: n('group', 'z') }),
      // malformed past an id the instance lacks: one reader of the form, so validation says it too
      op('set', { at: './zz/(group :id c)', key: 'radius', value: 2 }),
      op('set', { at: './zz/(exposed tip)/x', key: 'radius', value: 2 }),
    ];
    wrong.forEach((o, i) => {
      const key = o.kind === 'insert' ? 'parent' : 'at';
      const r = apply(o);
      expect(r.ok, `case ${i}`).toBe(false);
      expect(codes(r), `case ${i}`).toEqual([`repr.patch.op children.0.params.${key}`]);
      // validation says the same code at the same op
      const d = n('def', 'g', undefined, instance());
      const issues = validate(Lab, doc([d], use('v', 'g', { set: set(o) }))).filter((x) => x.code === 'repr.patch.op');
      expect(
        issues.map((x) => (x.path ?? []).slice(-5).join('.')),
        `case ${i}`,
      ).toEqual([`set.children.0.params.${key}`]);
    });
    const gone = apply(op('set', { at: './(exposed nope)', key: 'radius', value: 2 }));
    expect(codes(gone)).toEqual(['repr.patch.target children.0.params']);
    expect(
      overrideFromNode(Lab, set(op('set', { at: './(exposed nope)', key: 'radius', value: 2 })), exposed).gone,
    ).toEqual([0]);
  });

  it('reads an override with no base or result, and an exposed step as the ids it names', () => {
    const read = overrideFromNode(
      Lab,
      set(op('remove', { at: './(exposed tip)' }), op('remove', { at: './a' })),
      exposed,
    );
    expect(read.patch?.ops).toEqual([
      { op: 'remove', at: ['c', 'd'] },
      { op: 'remove', at: ['a'] },
    ]);
    const based = overrideFromNode(Lab, { ...set(), params: { base: 'f'.repeat(32) } });
    expect(codes(based)).toEqual(['repr.patch.op params']);
  });
});

describe('repr/codecs: a use’s override slot resolved with no registration', () => {
  const d = n('def', 'd', undefined, n('group', 'root', undefined, n('group', 'a')));
  const inserted = n('group', 'z', { target: address('/defs/d'), any: address('/defs/d') });
  const built = normalize(
    Lab,
    doc([d], use('u', 'd', { set: set(op('insert', { parent: '.', last: true, node: inserted })) })),
  );

  it('prints a declared ref inside an override’s insert plain, as anywhere the language declares one', () => {
    const text = printSexpr(built, { language: Lab });
    expect(text).toContain(':node (group z :target /defs/d :any (:$addr "/defs/d"))');
    const json = JSON.stringify(toJson(built, { language: Lab }));
    expect(json).toContain('"target":"/defs/d","any":{"$addr":"/defs/d"}');
  });

  it('reads it back to a tree that hashes as the built one', () => {
    for (const atoms of ['strings', 'typed'] as const) {
      const text = printSexpr(built, { language: Lab, atoms });
      const read = parseSexpr(text, { atoms });
      expect(read.issues).toEqual([]);
      const back = normalize(Lab, read.node!);
      expect(hashNode(back)).toBe(hashNode(built));
      expect(revisionOf(back)).toBe(revisionOf(built));
    }
  });
});
