/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Definitions and uses validated (_spec/schema.md "Definitions", "Parameters inside a body"): a language's
// definitions checked, a def's parameters as data and its body root, a use read as its def root's kind, its
// arguments, cycles and the nesting bound, unresolved defs and the resolver, holes by their parameters' types,
// relative refs inside a body, the change validation of defs and uses.

import { describe, expect, it } from 'vitest';
import { address, type Issue, type Node, type Value } from '../../tree/index.js';
import { typeFits } from '../definitions.js';
import { patchLanguage } from '../../patch.js';
import {
  checkLanguage,
  defineLanguage,
  type Language,
  normalize,
  type ParamType,
  validate,
  validateChanges,
} from '../index.js';
import { overrideLanguage } from '../ops.js';
import { doc, hole, Lab, n, set, use } from './defs-fixtures.js';

const codes = (issues: readonly Issue[]) => issues.map((i) => i.code);
const at = (issues: readonly Issue[]) => issues.map((i) => `${i.code} ${(i.path ?? []).join('.')}`);

const sizeDef = (body: Node, params: Record<string, unknown> = { s: { type: 'number', min: 0 } }) =>
  n('def', 'g', { params: params as never }, body);

describe('repr/schema: a language with definitions', () => {
  it('checks its kinds, forms and keys', () => {
    expect(checkLanguage(Lab)).toEqual([]);
    const broken = (patch: (l: Language) => Language) =>
      codes(checkLanguage(patch(Lab))).filter((c) => c === 'repr.schema.language.definitions').length;
    const defs = Lab.definitions!;
    expect(broken((l) => ({ ...l, definitions: { ...defs, def: 'nope' } }))).toBe(1); // no kind
    expect(broken((l) => ({ ...l, definitions: { ...defs, use: 'def' } }))).toBeGreaterThan(0); // named twice
    expect(broken((l) => ({ ...l, definitions: { ...defs, keys: { ...defs.keys, with: 'def' } } }))).toBeGreaterThan(0);
    expect(broken((l) => ({ ...l, definitions: { ...defs, exposed: 'group' } }))).toBe(1); // a kind of the language
    expect(broken((l) => ({ ...l, definitions: { ...defs, param: 'group' } }))).toBe(1); // not a data form
    expect(broken((l) => ({ ...l, definitions: { ...defs, maxNesting: 0 } }))).toBe(1);
    const kinds = Lab.kinds;
    const useKind = (params: object) => ({ ...l0, kinds: { ...kinds, use: { ...kinds.use, params } } }) as Language;
    const l0 = Lab as Language;
    const p = kinds.use.params;
    expect(broken(() => useKind({ ...p, def: { type: 'ref', in: 'defs', doc: '' } }))).toBe(1);
    expect(broken(() => useKind({ ...p, with: { type: 'record', fields: { a: p.def }, doc: '' } }))).toBe(1);
    expect(broken(() => useKind({ ...p, set: { type: 'node', language: 'lab.patch', doc: '' } }))).toBe(1);
    const { set: _, ...noSet } = p;
    expect(broken(() => useKind(noSet))).toBe(1);
  });

  it('describes its override patch language, which validation resolves with no registration', () => {
    const o = overrideLanguage(Lab);
    expect(o.id).toBe('lab.override');
    expect(overrideLanguage(Lab)).toBe(o);
    expect(checkLanguage(o)).toEqual([]);
    expect(o.kinds.patch.params).toBeUndefined(); // no base, no result
    const tree = doc(
      [sizeDef(n('group', 'b', undefined, n('leaf', 'c', { radius: 1 })))],
      use('u', 'g', { with: { s: 1 }, set: set(n('set', undefined, { at: './c', key: 'radius', value: 2 })) }),
    );
    expect(validate(Lab, tree)).toEqual([]);
    expect(normalize(Lab, tree)).toBe(tree);
  });
});

describe('repr/schema: a definition', () => {
  const ok = n('group', 'b');
  it('reads its parameters as data', () => {
    const v = (params: Record<string, unknown>) =>
      at(validate(Lab, doc([n('def', 'g', { params: params as never }, ok)])));
    expect(v({ a: { type: 'number', min: 0, default: 1 }, b: { type: 'string', required: true } })).toEqual([]);
    expect(v({ a: { type: 'nope' } })).toEqual(['repr.schema.def.parameter children.0.children.0.params.params.a']);
    expect(v({ a: { type: 'list' } })).toEqual(['repr.schema.def.parameter children.0.children.0.params.params.a']);
    expect(v({ a: 'number' })).toEqual(['repr.schema.def.parameter children.0.children.0.params.params.a']);
    expect(v({ a: { type: 'number', min: 0, default: -1 } })).toEqual([
      'repr.schema.def.default children.0.children.0.params.params.a',
    ]);
    expect(v({ a: { type: 'number', required: true, default: 1 } })).toEqual([
      'repr.schema.def.parameter children.0.children.0.params.params.a',
    ]);
    expect(v({ a: { type: 'number', min: 2, max: 1 } })).toEqual([
      'repr.schema.def.parameter children.0.children.0.params.params.a',
    ]);
  });

  it('holds one body root, with an id', () => {
    const v = (...body: Node[]) => codes(validate(Lab, doc([n('def', 'g', undefined, ...body)])));
    expect(v(ok)).toEqual([]);
    expect(v()).toEqual(['repr.schema.def.body']);
    expect(v(ok, n('group', 'c'))).toEqual(['repr.schema.def.body']);
    expect(v({ kind: 'group' })).toEqual(['repr.schema.def.body', 'repr.schema.id.missing']);
  });

  it('checks its body root with no parent rule (read at each use), its children with theirs', () => {
    expect(codes(validate(Lab, doc([n('def', 'g', undefined, n('leaf', 'l', { radius: 1 }))])))).toEqual([]);
    expect(codes(validate(Lab, doc([n('def', 'g', undefined, n('group', 'b', undefined, n('defs', 'x')))])))).toEqual([
      'repr.schema.parent.invalid',
    ]);
  });
});

describe('repr/schema: a use', () => {
  const leafDef = n(
    'def',
    'l',
    { params: { r: { type: 'number', min: 0, required: true } } },
    n('leaf', 'x', { radius: hole('r') }),
  );
  const groupDef = n('def', 'g', undefined, n('group', 'b', { color: 'red' }, n('leaf', 'c', { radius: 1 })));

  it("is read as its def root's kind: its parent rule, a kind-typed slot", () => {
    expect(codes(validate(Lab, doc([groupDef], use('u', 'g'))))).toEqual([]);
    expect(at(validate(Lab, doc([leafDef], use('u', 'l', { with: { r: 1 } }))))).toEqual([
      'repr.schema.parent.invalid children.1.kind',
    ]);
    expect(codes(validate(Lab, doc([leafDef], n('group', 'h', undefined, use('u', 'l', { with: { r: 1 } })))))).toEqual(
      [],
    );
    expect(codes(validate(Lab, doc([groupDef], n('group', 'h', { look: use(undefined, 'g') }))))).toEqual([]);
    expect(
      at(validate(Lab, doc([leafDef], n('group', 'h', { look: use(undefined, 'l', { with: { r: 1 } }) })))),
    ).toEqual(['repr.schema.slot.kind children.1.params.look']);
  });

  it("checks its own params as its def root's, a param the root writes no longer required", () => {
    expect(codes(validate(Lab, doc([groupDef], use('u', 'g', { color: 'blue', size: 2 }))))).toEqual([]);
    expect(at(validate(Lab, doc([groupDef], use('u', 'g', { size: -1, nope: 1 }))))).toEqual([
      'repr.schema.param.unknown children.1.params.nope',
      'repr.schema.param.range children.1.params.size',
    ]);
    // the leaf's radius is required: its body root writes it (a hole), so the use needs none
    expect(codes(validate(Lab, doc([leafDef], n('group', 'h', undefined, use('u', 'l', { with: { r: 1 } })))))).toEqual(
      [],
    );
  });

  it('has no children: its content is its overrides', () => {
    expect(at(validate(Lab, doc([groupDef], { ...use('u', 'g'), children: [n('leaf', 'z', { radius: 1 })] })))).toEqual(
      ['repr.schema.parent.invalid children.1.children.0.kind'],
    );
  });

  it('checks its arguments by its parameters', () => {
    const d = n(
      'def',
      'g',
      { params: { a: { type: 'integer', required: true }, b: { type: 'string', default: 'x' } } },
      n('group', 'b', { count: hole('a'), color: hole('b') }),
    );
    const v = (args: Record<string, unknown>) => at(validate(Lab, doc([d], use('u', 'g', { with: args as never }))));
    expect(v({ a: 1 })).toEqual([]);
    expect(v({ a: 1, b: 'y' })).toEqual([]);
    expect(v({})).toEqual(['repr.schema.def.arg_missing children.1.params.with.a']);
    expect(v({ a: 1, c: 2 })).toEqual(['repr.schema.def.arg_unknown children.1.params.with.c']);
    expect(v({ a: 1.5 })).toEqual(['repr.schema.param.type children.1.params.with.a']);
    expect(v({ a: 1, b: 2 })).toEqual(['repr.schema.param.type children.1.params.with.b']);
  });

  it('is a warning when its def is found nowhere, and is not checked further; a resolver finds one', () => {
    const tree = doc([], use('u', 'lib/g', { with: { nope: 1 }, color: 1 }));
    expect(validate(Lab, tree)).toMatchObject([
      { code: 'repr.schema.def.unresolved', severity: 'warning', path: ['children', 1, 'params', 'def'] },
    ]);
    const resolve = (a: readonly string[]) =>
      a.join('/') === 'defs/lib/g' ? { def: groupDef, hash: 'lib:g' } : undefined;
    expect(at(validate(Lab, tree, { resolve }))).toEqual([
      'repr.schema.param.type children.1.params.color',
      'repr.schema.def.arg_unknown children.1.params.with.nope',
    ]);
  });

  it('refuses a cycle of definitions and a chain past the nesting bound', () => {
    const a = n('def', 'a', undefined, use('r', 'b'));
    const b = n('def', 'b', undefined, use('r', 'a'));
    expect(codes(validate(Lab, doc([a, b], use('u', 'a'))))).toContain('repr.schema.def.cycle');
    const self = n('def', 's', undefined, n('group', 'b', undefined, use('x', 's')));
    expect(codes(validate(Lab, doc([self])))).toEqual(['repr.schema.def.cycle']);
    const Tight = { ...Lab, definitions: { ...Lab.definitions!, maxNesting: 2 } } as Language;
    const chain = [n('def', 'd1', undefined, use('r', 'd2')), n('def', 'd2', undefined, use('r', 'd3')), groupDef];
    chain[2] = n('def', 'd3', undefined, n('group', 'b'));
    expect(codes(validate(Tight, doc(chain.slice(1), use('u', 'd2'))))).toEqual([]);
    expect(codes(validate(Tight, doc(chain, use('u', 'd1'))))).toContain('repr.schema.def.nesting');
    // a def's answer never depends on which use was read first: d2, below the chain cut at d1's use, read before the
    // defs' bodies, is still within the bound
    const first = n(
      'doc',
      undefined,
      undefined,
      use('u', 'd1'),
      use('w', 'd2'),
      use('v', 'd3'),
      n('defs', 'defs', undefined, ...chain),
    );
    expect(at(validate(Tight, first)).filter((c) => c.startsWith('repr.schema.def.nesting'))).toEqual([
      'repr.schema.def.nesting children.0.params.def',
    ]);
    const deeper = [0, 1, 2, 3, 4].map((i) =>
      n('def', `e${i}`, undefined, i < 4 ? use('r', `e${i + 1}`) : n('group', 'b')),
    );
    const many = codes(validate(Tight, doc(deeper, use('u', 'e0'), use('v', 'e4'), use('w', 'e3'))));
    // the uses of e1 (depth 4) and e2 (depth 3) in bodies, and u: never v or w
    expect(many.filter((c) => c === 'repr.schema.def.nesting').length).toBe(3);
  });

  it('names its def by a plain address of one node: a subtree or a form is a wrong address', () => {
    const v = (def: Value) => at(validate(Lab, doc([groupDef], n('use', 'u', { def }))));
    const wrong = ['repr.schema.ref.address children.1.params.def'];
    expect(v(address('/defs/*'))).toEqual(wrong);
    expect(v('/defs/*')).toEqual(wrong);
    expect(v(address('/defs/(def :id g)'))).toEqual(wrong);
    expect(v('/defs/(def :id g)')).toEqual(wrong);
    expect(v(address('/defs/g'))).toEqual([]);
  });

  it('names its def by a relative address against itself; inside a body or without an address it cannot', () => {
    const tree = doc([groupDef], n('group', 'h', undefined, use('u', '../../defs/g')));
    expect(codes(validate(Lab, tree))).toEqual([]);
    const inBody = n('def', 'o', undefined, n('group', 'b', undefined, use('x', '../../g')));
    expect(at(validate(Lab, doc([groupDef, inBody])))).toEqual([
      'repr.schema.def.outward children.0.children.1.children.0.children.0.params.def',
    ]);
    expect(at(validate(Lab, doc([groupDef], n('group', 'h', { look: use(undefined, '../defs/g') }))))).toEqual([
      'repr.tree.address.relative children.1.params.look.params.def',
    ]);
  });
});

describe('repr/schema: holes', () => {
  const v = (params: Record<string, unknown>, body: Node) =>
    at(validate(Lab, doc([n('def', 'g', { params: params as never }, body)])));
  const P = 'children.0.children.0.children.0.params';

  it('fit a typed slot where every value of their parameter does', () => {
    expect(v({ s: { type: 'number', min: 1 } }, n('group', 'b', { size: hole('s') }))).toEqual([]);
    expect(v({ s: { type: 'number' } }, n('group', 'b', { size: hole('s') }))).toEqual([
      `repr.schema.def.hole_type ${P}.size`,
    ]);
    expect(v({ s: { type: 'string' } }, n('group', 'b', { size: hole('s') }))).toEqual([
      `repr.schema.def.hole_type ${P}.size`,
    ]);
    expect(v({ s: { type: 'integer', min: 0 } }, n('group', 'b', { size: hole('s'), count: hole('s') }))).toEqual([]);
    expect(v({ t: { type: 'string', enum: ['a'] } }, n('group', 'b', { tags: ['x', hole('t')] }))).toEqual([]);
    expect(v({ t: { type: 'ref' } }, n('group', 'b', { target: hole('t'), any: { deep: [hole('t')] } }))).toEqual([]);
    expect(v({ t: { type: 'node', language: 'lab', kinds: ['group'] } }, n('group', 'b', { look: hole('t') }))).toEqual(
      [],
    );
  });

  it('name a parameter of their def, inside its body', () => {
    expect(v({}, n('group', 'b', { size: hole('s') }))).toEqual([`repr.schema.def.hole_unknown ${P}.size.args.0`]);
    expect(v({}, n('group', 'b', { any: [hole('s')] }))).toEqual([`repr.schema.def.hole_unknown ${P}.any.0.args.0`]);
    expect(at(validate(Lab, doc([], n('group', 'h', { size: hole('s'), any: { a: hole('s') } }))))).toEqual([
      'repr.schema.def.hole_outside children.1.params.size',
      'repr.schema.def.hole_outside children.1.params.any.a',
    ]);
    expect(v({ s: { type: 'number', min: 0 } }, n('group', 'b', { size: { kind: 'arg', args: [] } }))).toEqual([
      `repr.schema.args.count ${P}.size.args`,
    ]);
  });

  it('of an optional parameter with no default, refused in a required slot: give a default or make it required', () => {
    const leaf = (s: object) => v({ s }, n('group', 'b', undefined, n('leaf', 'l', { radius: hole('s') })));
    const L = 'children.0.children.0.children.0.children.0.params';
    expect(leaf({ type: 'number', min: 0 })).toEqual([`repr.schema.def.hole_type ${L}.radius`]);
    expect(leaf({ type: 'number', min: 0, required: true })).toEqual([]);
    expect(leaf({ type: 'number', min: 0, default: 1 })).toEqual([]);
    // an optional slot takes it: absent, the slot is absent
    expect(v({ s: { type: 'number', min: 0 } }, n('group', 'b', { size: hole('s') }))).toEqual([]);
  });

  it("pass an enclosing def's parameter to a nested use, by type", () => {
    const inner = n('def', 'i', { params: { r: { type: 'number', min: 0, required: true } } }, n('group', 'b'));
    const outer = (t: object) =>
      n(
        'def',
        'o',
        { params: { s: t as never } },
        n('group', 'b', undefined, use('x', 'i', { with: { r: hole('s') } })),
      );
    expect(codes(validate(Lab, doc([inner, outer({ type: 'number', min: 1, required: true })])))).toEqual([]);
    expect(codes(validate(Lab, doc([inner, outer({ type: 'number', min: 1, default: 2 })])))).toEqual([]);
    // optional, no default, where a value is required: an absent argument would leave the slot empty
    expect(codes(validate(Lab, doc([inner, outer({ type: 'number', min: 1 })])))).toEqual([
      'repr.schema.def.hole_type',
    ]);
    expect(codes(validate(Lab, doc([inner, outer({ type: 'number' })])))).toEqual(['repr.schema.def.hole_type']);
    expect(codes(validate(Lab, doc([inner], use('u', 'i', { with: { r: hole('s') } }))))).toEqual([
      'repr.schema.def.hole_outside',
    ]);
  });
});

describe('repr/schema: relative refs inside a body', () => {
  const v = (body: Node) => at(validate(Lab, doc([n('def', 'g', undefined, body)])));
  it('stay inside the body root', () => {
    expect(v(n('group', 'b', { target: address('./c') }, n('group', 'c', { target: address('..') })))).toEqual([]);
    expect(v(n('group', 'b', { target: address('../x') }))).toEqual([
      'repr.schema.def.outward children.0.children.0.children.0.params.target',
    ]);
    expect(v(n('group', 'b', { any: [address('../../x')] }))).toEqual([
      'repr.schema.def.outward children.0.children.0.children.0.params.any.0',
    ]);
    expect(v(n('group', 'b', { look: n('group', 'c', { target: address('./x') }) }))).toEqual([
      'repr.tree.address.relative children.0.children.0.children.0.params.look.params.target',
    ]);
  });

  it('and a ref argument inside a body is from the root', () => {
    const inner = n('def', 'i', { params: { t: { type: 'ref' } } }, n('group', 'b', { target: hole('t') }));
    const outer = n('def', 'o', undefined, n('group', 'b', undefined, use('x', 'i', { with: { t: './y' } })));
    expect(codes(validate(Lab, doc([inner, outer])))).toEqual(['repr.schema.def.outward']);
    expect(codes(validate(Lab, doc([inner], use('u', 'i', { with: { t: '../defs' } }))))).toEqual([]);
  });
});

describe('repr/schema: relative refs in content with no address, outside every body', () => {
  const { definitions: _, ...plain } = Lab;
  /** A data form of one untyped positional, under the root: no id, so no address. */
  const Forms = defineLanguage({
    id: 'forms',
    version: '0.0.0',
    root: 'doc',
    doc: '',
    kinds: {
      doc: { doc: '', parents: [] },
      f: { doc: '', parents: ['doc'], data: { args: [{ name: 'x', type: 'any', required: true, doc: '' }] } },
    },
  });

  it('have no holder: a slot’s node, an id-less node’s own params, a data form’s args; with definitions or without', () => {
    for (const lang of [Lab, plain]) {
      const v = (host: Node) => at(validate(lang, n('doc', undefined, undefined, host)));
      // an addressed holder: what it names is link integrity's, not validation's; so is an untyped value held there,
      // a node in it included
      expect(v(n('group', 'h', { target: address('./x'), any: [address('../x')] }))).toEqual([]);
      expect(v(n('group', 'h', { any: [n('group', 'c', { target: address('./x') })] }))).toEqual([]);
      expect(v(n('group', 'h', { look: n('group', 'c', { target: address('../x') }) }))).toEqual([
        'repr.tree.address.relative children.0.params.look.params.target',
      ]);
      expect(v(n('group', 'h', { look: n('group', 'c', { any: [address('./x')] }) }))).toEqual([
        'repr.tree.address.relative children.0.params.look.params.any.0',
      ]);
      expect(v(n('group', undefined, { target: address('./x') }))).toEqual([
        'repr.schema.id.missing children.0',
        'repr.tree.address.relative children.0.params.target',
      ]);
    }
    const form: Node = { kind: 'f', args: [[address('./x')]] };
    expect(at(validate(Forms, n('doc', undefined, undefined, form)))).toEqual([
      'repr.tree.address.relative children.0.args.0.0',
    ]);
  });

  it("have no holder in a use's override value either (the node the op writes has none)", () => {
    const ov = doc(
      [n('def', 'd', undefined, n('group', 'r'))],
      n(
        'group',
        'h',
        undefined,
        use('u', 'd', {
          set: set(
            n('set', undefined, { at: address('.'), key: 'look', value: n('group', 'c', { target: address('./x') }) }),
          ),
        }),
      ),
    );
    expect(at(validate(Lab, ov))).toEqual([
      'repr.tree.address.relative children.1.children.0.params.set.children.0.params.value.params.target',
    ]);
  });

  it('read a stored patch’s ops as content with a holder, in a copy of its language too', () => {
    const PL = patchLanguage(plain);
    const op = n('set', undefined, { at: '/h', key: 'look', value: n('group', 'c', { target: address('./x') }) });
    const stored: Node = { kind: 'patch', children: [op] };
    expect(at(validate(PL, stored))).toEqual([]);
    expect(at(validate({ ...PL, kinds: { ...PL.kinds } }, stored))).toEqual([]);
  });

  it('read a value shared between a stored patch and plain content in each: the plain one is reported', () => {
    const PL = patchLanguage(plain);
    const shared = [address('./x')];
    const Holder = defineLanguage({
      id: 'holder',
      version: '0.0.0',
      root: 'doc',
      doc: '',
      kinds: {
        doc: { doc: '', parents: [], params: { p: { type: 'node', language: PL.id, doc: '' } } },
        group: {
          doc: '',
          parents: ['doc'],
          params: { any: { type: 'any', doc: '' }, look: { type: 'node', language: 'holder', doc: '' } },
        },
      },
    });
    const stored: Node = { kind: 'patch', children: [n('set', undefined, { at: '/h', key: 'any', value: shared })] };
    const t = n('doc', undefined, { p: stored }, n('group', 'h', { look: n('group', 'c', { any: shared }) }));
    const languages = (id: string) => (id === PL.id ? PL : id === plain.id ? plain : undefined);
    expect(at(validate(Holder, t, { languages }))).toEqual([
      'repr.tree.address.relative children.0.params.look.params.any.0',
    ]);
  });

  it('read a doubled untyped value once an object: its bottom read a few times, not 2^16', () => {
    let reads = 0;
    const bottom = new Proxy([address('./x')], {
      get: (t, p, r) => {
        if (p === '0') reads++;
        return Reflect.get(t, p, r);
      },
    });
    let x: Value = bottom as Value;
    for (let i = 0; i < 16; i++) x = [x, x];
    for (const lang of [Lab, plain]) {
      reads = 0;
      expect(at(validate(lang, n('doc', undefined, { any: x })))).toEqual([]);
      expect(reads, lang.definitions ? 'with definitions' : 'without').toBeLessThan(10);
    }
  });

  it('read a doubled untyped value once an object: 2^40 places validate at once', () => {
    let x: Value = [1, address('./x')];
    for (let i = 0; i < 40; i++) x = [x, x];
    expect(at(validate(Lab, n('doc', undefined, { any: x })))).toEqual([]);
    expect(at(validate(plain, n('doc', undefined, { any: x })))).toEqual([]);
    // a default and an argument: read once an object, refused by the bound at once (the def's parameters, as
    // expansion counts them, at the def and at the use, whose arguments then are not read)
    const d = n('def', 'd', { params: { p: { type: 'any', default: x } } }, n('group', 'r', { any: hole('p') }));
    expect(at(validate(Lab, doc([d], n('group', 'h', undefined, use('u', 'd', { with: { p: x } })))))).toEqual([
      'repr.schema.def.nodes children.0.children.0.params.params',
      'repr.schema.def.nodes children.1.children.0.params.def',
    ]);
    // the arguments alone past it: said at the use
    const small = n('def', 'd', { params: { p: { type: 'any' } } }, n('group', 'r', { any: hole('p') }));
    expect(at(validate(Lab, doc([small], n('group', 'h', undefined, use('u', 'd', { with: { p: x } })))))).toEqual([
      'repr.schema.def.nodes children.1.children.0',
    ]);
  });
});

describe('repr/schema: the change validation of definitions', () => {
  const d = n(
    'def',
    'g',
    { params: { a: { type: 'integer', required: true } } },
    n('group', 'b', { count: hole('a') }, n('leaf', 'c', { radius: 1 })),
  );
  const root = doc([d], use('u', 'g', { with: { a: 1 } }));
  const none = { made: [], params: [], children: [], removed: [], moved: [] };

  it("re-checks a use whose keys changed, its def's parameters and a body's made nodes", () => {
    const bad = doc([d], use('u', 'g', { with: { b: 1 } }));
    expect(
      codes(validateChanges(Lab, bad, { ...none, params: [{ at: ['u'], keys: ['with'], where: 'params' }] })),
    ).toEqual(['repr.schema.def.arg_unknown', 'repr.schema.def.arg_missing']);
    const badDef = doc([n('def', 'g', { params: { a: { type: 'nope' } } }, d.children![0])], root.children![1]);
    expect(
      codes(
        validateChanges(Lab, badDef, { ...none, params: [{ at: ['defs', 'g'], keys: ['params'], where: 'params' }] }),
      ),
    ).toEqual(['repr.schema.def.parameter']);
    const made = doc([
      n('def', 'g', d.params, n('group', 'b', { count: hole('a') }, n('leaf', 'c', { radius: hole('z') }))),
    ]);
    expect(codes(validateChanges(Lab, made, { ...none, made: [['defs', 'g', 'b', 'c']] }))).toEqual([
      'repr.schema.def.hole_unknown',
    ]);
    expect(codes(validateChanges(Lab, made, { ...none, made: [['defs', 'g', 'b']] }))).toEqual([
      'repr.schema.def.hole_unknown',
    ]);
    // a moved use is read as its def root's kind
    const moved = doc([d], n('group', 'h', undefined, use('u', 'g', { with: { a: 1 } })));
    expect(codes(validateChanges(Lab, moved, { ...none, moved: [{ from: ['u'], to: ['h', 'u'] }] }))).toEqual([]);
    expect(codes(validateChanges(Lab, root, { ...none, moved: [{ from: ['h', 'u'], to: ['u'] }] }))).toEqual([]);
  });
});

describe('repr/schema: whether a parameter’s type fits a slot', () => {
  const t = (x: object) => x as ParamType;
  it('holds where every value of the parameter fits, and no more', () => {
    const fits: [object, object][] = [
      [
        { type: 'number', min: 1, max: 2 },
        { type: 'number', min: 0 },
      ],
      [{ type: 'integer' }, { type: 'number' }],
      [
        { type: 'string', enum: ['a'] },
        { type: 'symbol', enum: ['a', 'b'] },
      ],
      [
        { type: 'string', enum: ['ab'] },
        { type: 'string', pattern: '^a' },
      ],
      [
        { type: 'quantity', unit: 'nm' },
        { type: 'number', unit: 'nm' },
      ],
      [
        { type: 'list', of: { type: 'integer' }, 'max-length': 3 },
        { type: 'list', of: { type: 'number' } },
      ],
      [
        { type: 'union', of: [{ type: 'integer' }, { type: 'string' }] },
        { type: 'union', of: [{ type: 'string' }, { type: 'number' }] },
      ],
      [
        { type: 'ref', kinds: ['a'] },
        { type: 'ref', kinds: ['a', 'b'] },
      ],
      [
        { type: 'record', fields: { a: { type: 'integer', required: true } } },
        { type: 'record', fields: { a: { type: 'number', required: true }, b: { type: 'string' } } },
      ],
      [
        { type: 'column', of: 'float32' },
        { type: 'column', of: 'float32', missing: true },
      ],
      [{ type: 'boolean' }, { type: 'any' }],
    ];
    const misfits: [object, object][] = [
      [{ type: 'number' }, { type: 'number', min: 0 }],
      [{ type: 'number' }, { type: 'integer' }],
      [{ type: 'string' }, { type: 'string', enum: ['a'] }],
      [{ type: 'string' }, { type: 'string', pattern: '^a' }],
      [
        { type: 'number', unit: 'nm' },
        { type: 'number', unit: 'A' },
      ],
      [
        { type: 'list', of: { type: 'number' } },
        { type: 'list', of: { type: 'integer' } },
      ],
      [{ type: 'union', of: [{ type: 'integer' }, { type: 'boolean' }] }, { type: 'number' }],
      [{ type: 'ref' }, { type: 'ref', kinds: ['a'] }],
      [{ type: 'ref', in: 'x' }, { type: 'ref' }],
      [
        { type: 'record', fields: { a: { type: 'integer' } } },
        { type: 'record', fields: { a: { type: 'integer', required: true } } },
      ],
      [
        { type: 'column', of: 'float32', missing: true },
        { type: 'column', of: 'float32' },
      ],
      [{ type: 'any' }, { type: 'number' }],
    ];
    for (const [p, s] of fits) expect(typeFits(t(p), t(s)), JSON.stringify([p, s])).toBe(true);
    for (const [p, s] of misfits) expect(typeFits(t(p), t(s)), JSON.stringify([p, s])).toBe(false);
  });
});
