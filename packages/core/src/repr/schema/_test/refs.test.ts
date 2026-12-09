/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Refs as address atoms (_spec/schema.md "Schema", "Normalization"): an address string in a plain `ref` slot normalizes
// to its atom (inside lists, records, maps, unions, tables and slots); a `ref` with `in` takes a bare id and stays a
// string; validation takes the atom in a plain ref and refuses it where an id is taken; a string outside a `ref` slot
// is never made a ref.

import { describe, expect, it } from 'vitest';
import { createBuilder } from '../../builder/index.js';
import { parseJson, printJson } from '../../codecs/json/index.js';
import { MsgPackCodec } from '../../codecs/msgpack/index.js';
import { parseSexpr, printSexpr } from '../../codecs/sexpr/index.js';
import { type AddressAtom, address, hashNode, isAddressAtom, type Node, sym } from '../../tree/index.js';
import { defineLanguage, normalize, normalizeValue, type ParamsOf, validate } from '../index.js';

const doc = '';
const Refs = defineLanguage({
  id: 'refs',
  version: '0.0.0',
  root: 'doc',
  doc,
  kinds: {
    doc: {
      doc,
      parents: [],
      params: {
        to: { type: 'ref', doc },
        id: { type: 'ref', in: '/data', doc },
        many: { type: 'list', of: { type: 'ref', doc }, doc },
        rec: { type: 'record', fields: { at: { type: 'ref', doc } }, doc },
        map: { type: 'map', of: { type: 'ref', doc }, doc },
        either: {
          type: 'union',
          of: [
            { type: 'number', doc },
            { type: 'ref', doc },
          ],
          doc,
        },
        text: {
          type: 'union',
          of: [
            { type: 'string', doc },
            { type: 'ref', doc },
          ],
          doc,
        },
        label: { type: 'string', doc },
        extra: { type: 'any', doc },
        rows: { type: 'table', columns: { at: { type: 'list', of: { type: 'ref', doc }, doc } }, doc },
        slot: { type: 'node', language: 'refs', kinds: ['leaf'], doc },
      },
    },
    leaf: { doc, parents: ['doc'], ids: 'required', params: { to: { type: 'ref', doc } } },
  },
});

const root = (params: Record<string, unknown>): Node => ({ kind: 'doc', params: params as Node['params'] });

describe('repr/schema: refs as address atoms', () => {
  it('normalizes an address string in a plain ref to its atom, everywhere a ref is typed', () => {
    const n = normalize(
      Refs,
      root({
        to: '/a/b',
        id: 'p53',
        many: ['/a', '/b/(range :from 1 :to 2)'],
        rec: { at: '/c' },
        map: { k: '/d' },
        either: '/e',
        rows: { at: ['/f'] },
        slot: { kind: 'leaf', id: 'x', params: { to: '/g' } },
      }),
    );
    const p = n.params!;
    expect(p.to).toEqual(address('/a/b'));
    expect(isAddressAtom(p.to)).toBe(true);
    expect(p.id).toBe('p53');
    expect(p.many).toEqual([address('/a'), address('/b/(range :from 1 :to 2)')]);
    expect((p.rec as Record<string, unknown>).at).toEqual(address('/c'));
    expect((p.map as Record<string, unknown>).k).toEqual(address('/d'));
    expect(p.either).toEqual(address('/e'));
    expect(((p.rows as Record<string, unknown>).at as unknown[])[0]).toEqual(address('/f'));
    expect((p.slot as Node).params!.to).toEqual(address('/g'));
    // one text's atom is shared, and a normalized tree normalizes to itself
    expect(normalize(Refs, root({ to: '/a/b' })).params!.to).toBe(p.to);
    expect(normalize(Refs, n)).toBe(n);
    expect(validate(Refs, n)).toEqual([]);
  });

  it('keeps a string where no plain ref types it: an id, a string, any, a union reading it as a string', () => {
    const n = normalize(Refs, root({ id: 'p53', label: '/a', extra: ['/a', { x: '/b' }], text: '/a' }));
    expect(n.params).toEqual({ id: 'p53', label: '/a', extra: ['/a', { x: '/b' }], text: '/a' });
    // a bare id read as a symbol is its name, as before
    expect(normalize(Refs, root({ id: sym('p53') })).params!.id).toBe('p53');
    // what does not parse is left for validation
    expect(normalize(Refs, root({ to: 'nope' })).params!.to).toBe('nope');
    expect(normalizeValue({ type: 'ref', doc }, '/a//b')).toBe('/a//b');
  });

  it('reads the atom in a plain ref and refuses it where a bare id is taken', () => {
    expect(validate(Refs, root({ to: address('/a'), many: [address('/b')], either: address('/c') }))).toEqual([]);
    expect(validate(Refs, root({ id: address('/a') })).map((i) => [i.code, i.path?.join('/')])).toEqual([
      ['repr.schema.ref.address', 'params/id'],
    ]);
  });

  it('gives one tree, one hash, for a ref written as a string or read as an atom', () => {
    const s = parseSexpr('(doc :to /a/b :many [/c])').node!;
    const t = parseSexpr('(doc :to /a/b :many [/c])', { atoms: 'typed' }).node!;
    expect(isAddressAtom(t.params!.to)).toBe(true);
    expect(typeof s.params!.to).toBe('string');
    expect(hashNode(normalize(Refs, s))).toBe(hashNode(normalize(Refs, t)));
  });

  it('builds refs as atoms; the builder takes a string or an atom, a read spec types them as atoms', () => {
    const b = createBuilder(Refs);
    const n = b.root({ to: '/a', many: [address('/b'), '/c'], id: 'p53' }, (d) => {
      d.leaf('x', { to: '/x' });
    });
    expect(n.params!.to).toEqual(address('/a'));
    expect(n.params!.many).toEqual([address('/b'), address('/c')]);
    expect(n.params!.id).toBe('p53');
    expect(n.children![0].params!.to).toEqual(address('/x'));
    // a read spec's params: a plain ref is an atom, a ref with `in` a string
    type P = ParamsOf<typeof Refs, 'doc'>;
    const to: AddressAtom | undefined = (n.params as P).to;
    const id: string | undefined = (n.params as P).id;
    expect([to?.text, id]).toEqual(['/a', 'p53']);
    // @ts-expect-error a read ref is no string
    const asText: string | undefined = (n.params as P).to;
    expect(asText).toBeDefined();
    // @ts-expect-error a ref with `in` takes no atom
    b.root({ id: address('/a') });
  });

  it('prints a ref bare with the language and tagged without; every codec reads it back to the same tree', () => {
    const tree = normalize(
      Refs,
      root({
        to: '/a/b',
        many: ['/a', '/b/(range :from 1 :to 2)'],
        rec: { at: '/c' },
        rows: { at: ['/f'] },
        slot: { kind: 'leaf', id: 'x', params: { to: '/g' } },
        extra: [address('/h')],
      }),
      { languages: (id) => (id === 'refs' ? Refs : undefined) },
    );
    const custom: Node = { ...tree, custom: { see: address('/i') } };
    const options = { language: Refs };
    const text = printSexpr(custom, options);
    expect(text).toContain(':to /a/b');
    expect(text).toContain('[/a /b/(range :from 1 :to 2)]');
    // outside a declared ref slot an atom stays tagged, with the language too
    expect(text).toContain('(:$addr "/h")');
    expect(text).toContain('(:$addr "/i")');
    const json = JSON.parse(printJson(custom, options));
    expect(json.params.to).toBe('/a/b');
    expect(json.params.slot.params.to).toBe('/g');
    expect(json.params.extra).toEqual([{ $addr: '/h' }]);
    // without a language every atom is tagged
    expect(printSexpr(custom)).toContain(':to (:$addr "/a/b")');
    expect(JSON.parse(printJson(custom)).params.to).toEqual({ $addr: '/a/b' });
    const want = hashNode(custom);
    const read = (n: Node | undefined) => hashNode(normalize(Refs, n!));
    expect(read(parseSexpr(text).node)).toBe(want);
    expect(read(parseJson(printJson(custom, options)).node)).toBe(want);
    expect(read(parseSexpr(printSexpr(custom, { ...options, atoms: 'typed' }), { atoms: 'typed' }).node)).toBe(want);
    expect(read(MsgPackCodec.decode(MsgPackCodec.encode(custom)).node)).toBe(want);
    // tagged, it reads back as atoms with no language at all
    expect(hashNode(parseSexpr(printSexpr(custom)).node!)).toBe(want);
    expect(hashNode(parseJson(printJson(custom)).node!)).toBe(want);
  });
  it('tags an atom with the language where a union would read its text back as a string', () => {
    const tree: Node = root({ text: address('/x'), either: address('/y') });
    const options = { language: Refs };
    const text = printSexpr(tree, options);
    expect(text).toContain(':text (:$addr "/x")');
    expect(text).toContain(':either /y');
    expect(JSON.parse(printJson(tree, options)).params.text).toEqual({ $addr: '/x' });
    const want = hashNode(tree);
    const read = (n: Node | undefined) => hashNode(normalize(Refs, n!));
    expect(read(parseSexpr(text).node)).toBe(want);
    expect(read(parseJson(printJson(tree, options)).node)).toBe(want);
  });
  it('writes an atom plain or tagged by its place: one container held by a declared and an untyped place', () => {
    // one list held by a declared ref list and by `any`: plain at the first, tagged at the second, as two copies are
    const shared = [address('/x')];
    const tree: Node = { ...root({ many: shared, extra: shared, rec: { at: address('/y') } }), custom: {} };
    const copies: Node = {
      ...root({ many: [address('/x')], extra: [address('/x')], rec: { at: address('/y') } }),
      custom: {},
    };
    const options = { language: Refs };
    const text = printSexpr(tree, options);
    expect(text).toContain(':many [/x]');
    expect(text).toContain(':extra [(:$addr "/x")]');
    expect(text).toContain(':rec (:at /y)');
    expect(text).toBe(printSexpr(copies, options));
    expect(JSON.parse(printJson(tree, options)).params.many).toEqual(['/x']);
    expect(JSON.parse(printJson(tree, options)).params.extra).toEqual([{ $addr: '/x' }]);
    expect(printJson(tree, options)).toBe(printJson(copies, options));
    const want = hashNode(tree);
    const read = (n: Node | undefined) => hashNode(normalize(Refs, n!));
    expect(read(parseSexpr(text).node)).toBe(want);
    expect(read(parseJson(printJson(tree, options)).node)).toBe(want);
  });
});
