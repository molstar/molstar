/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The atom objects in a language (_spec/README.md "Schema"): the `symbol`, `quantity` and `bytes` param types, a
// number with a unit taking a quantity, the units hook's `accepts`; their misuse by code, severity and path; and
// normalization reading an atom by its slot, so a spec read in either text dialect is one tree in its typed slots.

import { describe, expect, it } from 'vitest';
import { parseSexpr } from '../../codecs/sexpr/index.js';
import { internedSymbolCount } from '../../tree/values.js';
import {
  address,
  type Bytes,
  bytes,
  hashNode,
  type Node,
  pathToPointer,
  type Quantity,
  quantity,
  type Sym,
  sym,
  type Value,
} from '../../tree/index.js';
import {
  checkLanguage,
  defineLanguage,
  type Language,
  normalize,
  normalizeValue,
  type ParamsOf,
  type ParamType,
  type UnitsHook,
  validate,
} from '../index.js';

const Cell = defineLanguage({
  id: 'cell',
  version: '0.0.0',
  root: 'cell',
  doc: 'A language of named, measured things.',
  kinds: {
    cell: {
      doc: 'The root.',
      parents: [],
      params: {
        compartment: { type: 'symbol', enum: ['cytoplasm', 'nucleus'], doc: 'Where.' },
        term: { type: 'symbol', pattern: '^GO:[0-9]+$', doc: 'A term.' },
        label: { type: 'string', enum: ['a', '7.1uM', 'cytoplasm'], doc: 'A label.' },
        name: { type: 'string', doc: 'A name.' },
        conc: { type: 'quantity', unit: 'uM', doc: 'A concentration.' },
        any: { type: 'quantity', doc: 'Any quantity.' },
        size: { type: 'number', unit: 'nm', min: 0, doc: 'A size.' },
        count: { type: 'number', doc: 'A pure number.' },
        blob: { type: 'bytes', 'max-length': 2, doc: 'A payload.' },
        names: { type: 'list', of: { type: 'symbol', doc: 'A name.' }, doc: 'Names.' },
        sizes: { type: 'list', of: { type: 'number', unit: 'nm', min: 0, doc: 'A size.' }, doc: 'Sizes.' },
      },
    },
  },
});

/** Molar concentrations are one dimension, lengths another. */
const units: UnitsHook = {
  isUnit: (u) => ['uM', 'mM', 'nm', 'A'].includes(u),
  quantity: (text, unit) => {
    const m = /^(-?[0-9.]+)(nm|A)$/.exec(text);
    if (!m) return undefined;
    return unit === 'nm' ? { value: Number(m[1]) * (m[2] === 'A' ? 0.1 : 1) } : { message: 'Not a length' };
  },
  accepts: (q, unit) => (unit === 'uM' || unit === 'mM' ? /M$/.test(q.unit) : ['nm', 'A'].includes(q.unit)),
};

const cell = (params: Record<string, Value>): Node => ({ kind: 'cell', params });
const seen = (params: Record<string, Value>, hook?: UnitsHook) =>
  validate(Cell, cell(params), { units: hook }).map((i) => [i.code, i.severity, pathToPointer(i.path ?? [])]);

describe('repr/schema: the atom objects', () => {
  it('checks the new param types in a language, by code and address', () => {
    const broken: Language = {
      id: 'broken',
      version: '0',
      root: 'r',
      doc: '',
      kinds: {
        r: {
          doc: '',
          parents: [],
          params: {
            e: { type: 'symbol', enum: [], doc: '' },
            p: { type: 'symbol', pattern: '(', doc: '' },
            u: { type: 'quantity', unit: 'parsec', doc: '' },
            b: { type: 'bytes', 'max-length': -1, doc: '' },
            d: { type: 'symbol', default: 'a', doc: '' },
            q: { type: 'quantity', default: 1, doc: '' },
          },
        },
      },
    };
    expect(checkLanguage(broken, { units }).map((i) => [i.code, i.address])).toEqual([
      ['repr.schema.language.empty', '/r/e'],
      ['repr.schema.language.pattern', '/r/p'],
      ['repr.schema.language.unit', '/r/u'],
      ['repr.schema.language.range', '/r/b'],
      ['repr.schema.language.default', '/r/q'],
    ]);
    expect(checkLanguage(Cell, { units })).toEqual([]);
  });

  it('takes each atom in its slot, and reports a misfit by code, severity and path', () => {
    const ok = {
      compartment: sym('cytoplasm'),
      term: sym('GO:0005737'),
      label: sym('a'),
      name: quantity(7.1, 'uM'),
      conc: quantity(7.1, 'mM'),
      any: quantity(2, 'eV'),
      size: quantity(4.2, 'A'),
      count: 3,
      blob: bytes(new Uint8Array([1, 2])),
      names: [sym('a'), 'b'],
    };
    expect(seen(ok, units)).toEqual([]);
    expect(seen(ok)).toEqual([]);
    const error = (code: string, path: string) => [`repr.schema.param.${code}`, 'error', path];
    expect(seen({ compartment: sym('vacuole'), term: sym('p53'), label: sym('b') })).toEqual([
      error('enum', '/params/compartment'),
      error('pattern', '/params/term'),
      error('enum', '/params/label'),
    ]);
    expect(
      seen({
        compartment: 3,
        name: bytes(new Uint8Array(0)),
        conc: 7.1,
        any: '2eV',
        blob: new Uint8Array([1]),
        names: [address('/a')],
      }),
    ).toEqual([
      error('type', '/params/compartment'),
      error('type', '/params/name'),
      error('type', '/params/conc'),
      error('type', '/params/any'),
      error('type', '/params/blob'),
      error('type', '/params/names/0'),
    ]);
    expect(seen({ blob: bytes(new Uint8Array(3)) })).toEqual([error('range', '/params/blob')]);
    // a quantity where a pure number is; with the hook, one of another dimension
    expect(seen({ count: quantity(1, 'nm') })).toEqual([error('unit', '/params/count')]);
    expect(seen({ conc: quantity(1, 'nm'), size: quantity(1, 'uM') }, units)).toEqual([
      error('unit', '/params/conc'),
      error('unit', '/params/size'),
    ]);
    // a quantity string in a number slot with a unit is read by the unit grammar, hook or not
    expect(seen({ size: '4.2nm' }, units)).toEqual([]);
    expect(seen({ size: '4.2nm' })).toEqual([]);
    expect(seen({ size: '4.2uM' }, units)).toEqual([error('unit', '/params/size')]);
  });

  it('range-checks a quantity in its slot unit or by the hook, else not; validation and normalization agree', () => {
    const error = (code: string, path: string) => [`repr.schema.param.${code}`, 'error', path];
    const range = [error('range', '/params/size')];
    expect(seen({ size: quantity(-5, 'nm') })).toEqual(range);
    expect(seen({ size: quantity(-5, 'nm') }, units)).toEqual(range);
    expect(seen({ size: '-5nm' })).toEqual(range);
    expect(seen({ size: quantity(-5, 'A') })).toEqual([]); // no hook to convert it: not range-checked
    expect(seen({ size: quantity(-5, 'A') }, units)).toEqual(range); // the hook's -0.5 nm
    expect(seen({ sizes: [quantity(Number.POSITIVE_INFINITY, 'nm')] })).toEqual([error('range', '/params/sizes/0')]);
    expect(seen({ sizes: ['+infnm', '1nm'] })).toEqual([error('type', '/params/sizes/0')]);
    const samples: Value[] = ['-5nm', '4.2nm', '4.2A', '4.2uM', '2parsec', '4 nm', 'x', quantity(-1, 'nm'), 3, -3];
    for (const hook of [undefined, units])
      for (const x of samples) {
        const p = { size: x, sizes: [x] };
        expect(seen(normalize(Cell, cell(p)).params as Record<string, Value>, hook), String(x)).toEqual(seen(p, hook));
      }
  });

  it('reads a union by the member of the value’s own type first, whatever the order of its members', () => {
    const doc = '';
    const str = { type: 'string', doc } as const;
    const symb = { type: 'symbol', doc } as const;
    const qty = { type: 'quantity', doc } as const;
    const num = { type: 'number', unit: 'nm', doc } as const;
    const union = (...of: ParamType[]): ParamType => ({ type: 'union', of });
    const q = quantity(7.1, 'uM');
    for (const t of [union(str, symb), union(symb, str)]) {
      expect(normalizeValue(t, sym('a'))).toBe(sym('a'));
      expect(normalizeValue(t, 'a')).toBe('a');
    }
    for (const t of [union(str, qty), union(qty, str)]) {
      expect(normalizeValue(t, q)).toBe(q);
      expect(normalizeValue(t, '7.1uM')).toBe('7.1uM');
    }
    for (const t of [union(str, num), union(num, str)]) {
      expect(normalizeValue(t, quantity(4, 'nm'))).toEqual(quantity(4, 'nm'));
      expect(normalizeValue(t, '4nm')).toBe('4nm');
    }
    // no member of its own type: the lenient reading
    expect(normalizeValue(union(symb, { type: 'number', doc }), 'a')).toBe(sym('a'));
    expect(normalizeValue(union(str, { type: 'number', doc }), sym('a'))).toBe('a');
  });

  it('reads a Seq*-style spec under typed: a bare-id ref and a category column of symbols are their names', () => {
    const Track = defineLanguage({
      id: 'track',
      version: '0.0.0',
      root: 'view',
      doc: '',
      kinds: {
        view: {
          doc: '',
          parents: [],
          params: {
            target: { type: 'ref', in: '/data', doc: '' },
            labels: { type: 'column', of: 'category', doc: '' },
            rows: { type: 'table', columns: { type: { type: 'column', of: 'category', doc: '' } }, doc: '' },
          },
        },
      },
    });
    const text = '(view :target p53 :labels [a b a] :rows (:type [x y]))';
    const [s, t] = [parseSexpr(text).node!, parseSexpr(text, { atoms: 'typed' }).node!];
    expect(t.params!.target).toBe(sym('p53'));
    expect(validate(Track, t)).toEqual([]);
    expect(hashNode(normalize(Track, t))).toBe(hashNode(normalize(Track, s)));
    expect(normalize(Track, t).params!.target).toBe('p53');
    expect(validate(Track, { kind: 'view', params: { target: sym('a b') } }).map((i) => i.code)).toEqual([
      'repr.schema.ref.address',
    ]);
  });

  it('reads a string in a number slot without interning it: the symbol table grows only by symbols made', () => {
    const before = internedSymbolCount();
    const p = { size: 'not-a-quantity-7f3a', sizes: ['nor-this-9c1e'] };
    validate(Cell, cell(p));
    normalize(Cell, cell(p));
    expect(internedSymbolCount()).toBe(before);
    expect(sym('made-here-2b7d')).toBe(sym('made-here-2b7d'));
    expect(internedSymbolCount()).toBe(before + 1);
  });

  it('normalizes an atom by its slot: string to symbol, symbol to name, quantity to its printing, a quantity string to a quantity', () => {
    const n = normalize(
      Cell,
      cell({
        compartment: 'cytoplasm',
        label: sym('a'),
        name: quantity(7.1, 'uM'),
        size: '4.2nm',
        count: 3,
        names: ['a', sym('b')],
        conc: quantity(7.1, 'uM'),
      }),
    );
    expect(n.params).toEqual({
      compartment: sym('cytoplasm'),
      label: 'a',
      name: '7.1uM',
      size: quantity(4.2, 'nm'),
      count: 3,
      names: [sym('a'), sym('b')],
      conc: quantity(7.1, 'uM'),
    });
    expect(n.params!.compartment).toBe(sym('cytoplasm'));
    // a normalized tree normalizes to itself; a quantity is never converted
    expect(normalize(Cell, n)).toBe(n);
    expect(normalizeValue({ type: 'number', unit: 'nm' }, '4.2A')).toEqual(quantity(4.2, 'A'));
    expect(normalizeValue({ type: 'number', unit: 'nm' }, '4.2 nm')).toBe('4.2 nm');
    expect(normalizeValue({ type: 'any' }, 'cytoplasm')).toBe('cytoplasm');
  });

  it('reads a spec in either text dialect as one tree in its typed slots', () => {
    const text = '(cell :compartment cytoplasm :label a :name 7.1uM :size 4.2nm :names [a b])';
    const strings = normalize(Cell, parseSexpr(text).node!);
    const typed = normalize(Cell, parseSexpr(text, { atoms: 'typed' }).node!);
    expect(hashNode(strings)).toBe(hashNode(typed));
    expect(validate(Cell, typed)).toEqual([]);
  });

  it('types a param by its type: a symbol, a quantity, bytes, a number with a unit a number or a quantity', () => {
    type P = ParamsOf<typeof Cell, 'cell'>;
    const p: P = {
      compartment: sym('cytoplasm'),
      conc: quantity(1, 'uM'),
      blob: bytes(new Uint8Array(0)),
      size: quantity(1, 'nm'),
      count: 1,
    };
    const typed: [Sym | undefined, Quantity | undefined, Bytes | undefined, number | Quantity | undefined] = [
      p.compartment,
      p.conc,
      p.blob,
      p.size,
    ];
    const misuse = (): P[] => [
      // @ts-expect-error: a symbol slot holds a symbol
      { compartment: 'cytoplasm' },
      // @ts-expect-error: a quantity slot holds a quantity
      { conc: 1 },
      // @ts-expect-error: a pure number takes no quantity
      { count: quantity(1, 'nm') },
      // @ts-expect-error: bytes are no column
      { blob: new Uint8Array(0) },
    ];
    expect([typed.length, misuse.length]).toEqual([4, 0]);
  });
});
