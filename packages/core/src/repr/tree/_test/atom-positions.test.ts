/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Every generic walker checks the four atom objects first (_spec/README.md "Values"): a seeded test putting each atom
// at every value position (a param, a list, a record, custom data, a data form's args, a table's extra column) through
// the hash, equality, normalization, validation, a patch's `set` and every codec. An atom read as a record would hash as
// its fields, compare equal to a record of them, or come back from a codec as one.

import { describe, expect, it } from 'vitest';
import type { Codec } from '../../codec/index.js';
import { JsonCodec } from '../../codecs/json/index.js';
import { MsgPackCodec } from '../../codecs/msgpack/index.js';
import { sexprCodec } from '../../codecs/sexpr/index.js';
import { applyPatch } from '../../patch.js';
import { setIn } from '../../patch/paths.js';
import { defineLanguage, normalize, validate } from '../../schema/index.js';
import {
  type Atom,
  address,
  bytes,
  hashNode,
  isRecord,
  type Node,
  quantity,
  sym,
  type Value,
  valuesEqual,
} from '../index.js';

const any = { type: 'any', doc: 'Anything.' } as const;

const Positions = defineLanguage({
  id: 'positions',
  version: '0.0.0',
  root: 'doc',
  doc: 'Every value position.',
  kinds: {
    doc: {
      doc: 'The root.',
      parents: [],
      params: {
        any,
        list: { type: 'list', of: any, doc: 'A list.' },
        rec: { type: 'record', fields: { x: any }, doc: 'A record.' },
        rows: {
          type: 'table',
          columns: { start: { type: 'column', of: 'int32', required: true, doc: 'Starts.' } },
          doc: 'A table.',
        },
        slot: { type: 'node', language: 'positions', doc: 'A slot.' },
      },
    },
    expr: { doc: 'A data form.', parents: [], data: { args: [{ name: 'x', ...any }] } },
  },
});

const Codecs: readonly Codec[] = [JsonCodec, MsgPackCodec, sexprCodec(), sexprCodec({ atoms: 'typed' })];
const DataForms = new Set(['expr']);

/** A small seeded generator (mulberry32). */
function random(seed: number) {
  return () => {
    seed = (seed + 0x6d2b79f5) | 0;
    let t = Math.imul(seed ^ (seed >>> 15), 1 | seed);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

const Names = ['cytoplasm', 'GO:0005737', 'a', '0x10', 'true', 'p53', 'ä', 'a b', ''];
const Units = ['uM', 'nm', 'eV', 'kT/nm2', 'A', 'um3'];
const Numbers = [7.1, 0, -0, Number.NaN, Number.POSITIVE_INFINITY, -2.5e-9, 94, 1e21];
const Addresses = [
  '/',
  '/data/p53',
  '/a/*',
  '/data/p53/(range :from 94 :to 292)',
  '/cell/(chain :id A)',
  '.',
  '../../c',
  './a/(range :from 1)',
];

/** An atom object and a twin made apart (equal, not the same object unless interned). */
function atomPair(next: () => number): [Atom, Atom] {
  const pick = <T>(xs: readonly T[]) => xs[Math.floor(next() * xs.length)];
  switch (Math.floor(next() * 4)) {
    case 0: {
      const n = pick(Names);
      return [sym(n), sym(n)];
    }
    case 1: {
      const [v, u] = [pick(Numbers), pick(Units)];
      return [quantity(v, u), quantity(v, u)];
    }
    case 2: {
      const a = pick(Addresses);
      return [address(a), address(a)];
    }
    default: {
      const data = Uint8Array.from({ length: Math.floor(next() * 6) }, () => Math.floor(next() * 256));
      return [bytes(data), bytes(data.slice())];
    }
  }
}

/** What an atom would be if a walker read it as a record: its own fields. */
function asRecord(a: Atom): Value {
  return { ...(a as object) } as Value;
}

/** The tree with `atom` at one position. */
const Places: readonly { readonly name: string; readonly tree: (a: Value) => Node }[] = [
  { name: 'a param', tree: (a) => ({ kind: 'doc', params: { any: a } }) },
  { name: 'a list', tree: (a) => ({ kind: 'doc', params: { list: [1, a, 'x'] } }) },
  { name: 'a record', tree: (a) => ({ kind: 'doc', params: { rec: { x: a } } }) },
  { name: 'custom data', tree: (a) => ({ kind: 'doc', custom: { x: a, y: [a] } }) },
  { name: "a data form's args", tree: (a) => ({ kind: 'doc', params: { slot: { kind: 'expr', args: [a] } } }) },
  {
    name: "a table's extra column",
    tree: (a) => ({ kind: 'doc', params: { rows: { start: new Int32Array([1, 2]), extra: [a, a] } } }),
  },
];

describe('repr: the atom objects at every value position', () => {
  const next = random(0x5eed);
  for (let round = 0; round < 40; round++) {
    const [atom, twin] = atomPair(next);
    const place = Places[round % Places.length];
    it(`${round}: ${(atom as object).constructor.name} in ${place.name}`, () => {
      const tree = normalize(Positions, place.tree(atom));
      // equality: by content, never as a record of its fields
      expect(valuesEqual(atom, twin)).toBe(true);
      expect(valuesEqual(atom, asRecord(atom))).toBe(false);
      expect(isRecord(atom)).toBe(false);
      // normalization keeps it, the same object; validation reads it as a value
      expect(normalize(Positions, tree)).toBe(tree);
      expect(validate(Positions, tree)).toEqual([]);
      // a patch's set writes it, and an equal one is a no-op (an address atom is a ref, dangling here: allowed)
      const loose = { allowDangling: true };
      const set = applyPatch({ kind: 'doc' }, { ops: [{ op: 'set', at: [], key: 'any', value: atom }] }, loose);
      expect(set.ok && set.root.params?.any).toBe(atom);
      const again = applyPatch(
        set.ok ? set.root : tree,
        { ops: [{ op: 'set', at: [], key: 'any', value: twin }] },
        loose,
      );
      expect(again.ok && again.changed).toBe(false);
      // a write through it (a path into its fields, as a ref rewrite writes) changes nothing: no record to write into
      const field = Object.keys(atom as object)[0];
      const holder: Value = { x: atom };
      expect(setIn(holder, ['x', field], 'forged')).toBe(holder);
      expect(setIn(atom, [field], 'forged')).toBe(atom);
      // the hash: a twin's tree hashes alike, the record of its fields does not
      expect(hashNode(normalize(Positions, place.tree(twin)))).toBe(hashNode(tree));
      expect(hashNode(place.tree(asRecord(atom)))).not.toBe(hashNode(tree));
      // every codec gives it back
      for (const codec of Codecs) {
        const back = (codec as Codec<string>).decode((codec as Codec<string>).encode(tree), { dataForms: DataForms });
        expect(back.issues, codec.id).toEqual([]);
        expect(hashNode(normalize(Positions, back.node!)), codec.id).toBe(hashNode(tree));
      }
    });
  }
});
