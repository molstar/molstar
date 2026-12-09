/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The CBOR codec of the tree (`_spec/codecs.md` "Codecs", CBOR), on `data/cbor`'s encoder and decoder and their tag
// hooks. The shape is JSON's and MessagePack's: a node is a map `{ kind, id?, params?, custom?, children?, args?,
// remarks? }` (keys in that order) under the node tag, a record a map with no tag, a list an array; so a reader with no
// tag table still sees maps, and `json(cbor(x))` is `json(x)`. CBOR has the atoms MessagePack lacks: NaN, ±Infinity
// and -0 as half floats, a bigint as a bignum (tags 2, 3), bytes as a byte string, a typed column as RFC 8746's
// little-endian typed-array tags. What CBOR lacks is a block of eight tags from `tagBase`: the node, a symbol (its
// name), a quantity (`[value, unit]`), an address (its canonical text), a category column (`[dict, codes]`, codes an
// int32 typed array); three spare. The encoder writes a column's bytes where they are, each typed column and a
// category's codes padded by nested self-describe tags to start aligned to its element size; the decoder gives a view
// into its input where the payload is aligned, else one copy, and never writes its input.

import type { Codec, DecodeOptions, Decoded } from '../../codec/index.js';
import { readRemarks, remarkToPlain } from '../../codec/remarks.js';
import {
  type AddressAtom,
  assertKeys,
  assertPrintable,
  type Bytes,
  CategoryColumn,
  type Column,
  canonicalColumn,
  categoryFromCodes,
  defineIssues,
  IdHint,
  IdPattern,
  type Issue,
  isColumn,
  isNode,
  isReservedKey,
  issueOf,
  KindHint,
  isOperatorKind,
  KindPattern,
  MaxDepth,
  type Node,
  type Quantity,
  type Remark,
  type Sym,
  TreeIssues,
  type TreePath,
  type Value,
  type ValueRecord,
} from '../../tree/index.js';
import { bytes, isAddressAtom, isAtomObject, isBytes, isSym, quantity, sym, UnitPattern } from '../../tree/values.js';
import { addressAtomOf, parseAddress } from '../../tree/address.js';
import { CborError, type CborTagDecoder, decodeCbor } from '../../../data/cbor/decode.js';
import { type CborAligned, CborSelfDescribeTag, CborTag, encodeCbor } from '../../../data/cbor/encode.js';
import { CborRefusedTypedArrayTags, cborColumnDecoder, cborColumnEncoder } from '../../../data/cbor/typed-arrays.js';

/** The tags of the block, as offsets from `tagBase`. */
export const CborTreeTag = {
  node: 0,
  symbol: 1,
  quantity: 2,
  address: 3,
  category: 4,
  // 5-7 spare
} as const;

/**
 * The default base of the block: 45504-45511 (`0xb1c0`-`0xb1c7`, "bio"), eight tags in IANA's first-come first-served
 * range (32768 and up, RFC 8949 §9.2: no specification needed, so it can be registered once the shapes hold), below
 * 65536 so a node's tag costs three bytes (`d9 b1 c0`), aligned to eight so the block is one hex run. Clear of CBOR's
 * own tags the codec reads (2, 3, 64-87, 55799). A candidate, checked free in the registry before it ships and
 * registered later: a holder that writes documents names the base it used.
 */
export const DefaultCborTagBase = 0xb1c0;

export interface CborOptions {
  /** The first of the block's eight tags (`DefaultCborTagBase`). */
  readonly tagBase?: number;
  /** Start with the self-describe tag (55799), so a reader tells CBOR from MessagePack and JSON (default `true`). */
  readonly selfDescribe?: boolean;
}

/** The codes of reading bytes that are no tree. */
export const CborIssues = defineIssues('repr.codec.cbor', {
  'repr.codec.cbor.syntax': {
    severity: 'error',
    description: 'The bytes are not one CBOR item: truncated, malformed, or followed by more bytes',
  },
  'repr.codec.cbor.duplicate_key': {
    severity: 'error',
    description: 'A map names the same key twice',
  },
  'repr.codec.cbor.key_type': {
    severity: 'error',
    description: 'A map has a key that is not a text string',
  },
  'repr.codec.cbor.tag': {
    severity: 'error',
    description:
      'A tag the tree has no value for: unknown, a spare of the block, or a typed array no column holds (64-bit, float16, float128)',
  },
});

const NodeKeys = new Set(['kind', 'id', 'params', 'custom', 'children', 'args', 'remarks']);
/** The block may not cover the tags the codec reads itself. */
const Reserved = (t: number) => t === 2 || t === 3 || (t >= 64 && t <= 87) || t === CborSelfDescribeTag;

function checkTagBase(base: number): number {
  if (!Number.isSafeInteger(base) || base < 0 || !Number.isSafeInteger(base + 7))
    throw new Error(`A CBOR tag base is a non-negative integer, not ${base}`);
  for (let t = base; t < base + 8; t++)
    if (Reserved(t)) throw new Error(`The CBOR tag block ${base}-${base + 7} covers tag ${t}, which CBOR defines`);
  return base;
}

// ---------------------------------------------------------------------------------------------------------------
// Encoding

/** The tree as plain maps, arrays and atoms, with `CborTag` for what CBOR lacks; columns are not walked. */
class Encoder {
  constructor(readonly base: number) {}

  node(node: Node): CborTag {
    assertPrintable(node);
    const out: Record<string, unknown> = { kind: node.kind };
    if (node.id !== undefined) out.id = node.id;
    if (node.params !== undefined) out.params = this.record(node.params);
    if (node.custom !== undefined) out.custom = this.record(node.custom);
    if (node.children !== undefined) out.children = node.children.map((c) => this.node(c));
    if (node.args?.length) out.args = node.args.map((v) => this.value(v));
    if (node.remarks?.length) out.remarks = node.remarks.map((r) => remarkToPlain(r, (d) => this.record(d)));
    return new CborTag(this.base + CborTreeTag.node, out);
  }

  record(record: ValueRecord): Record<string, unknown> {
    assertKeys(record);
    const out: Record<string, unknown> = {};
    // an `undefined` value is absent, as in the other encodings and the hash
    for (const key of Object.keys(record)) if (record[key] !== undefined) out[key] = this.value(record[key]);
    return out;
  }

  value(value: Value): unknown {
    // numbers (NaN, ±Infinity, -0 half floats), bigints (bignums), strings and booleans are CBOR's own
    if (value === null || typeof value !== 'object') return value;
    if (isAtomObject(value)) return this.atom(value);
    if (isColumn(value)) return this.column(value);
    if (Array.isArray(value)) return value.map((v) => this.value(v));
    if (isNode(value)) return this.node(value);
    return this.record(value as ValueRecord);
  }

  atom(value: Sym | Quantity | AddressAtom | Bytes): unknown {
    if (isBytes(value)) return value.data;
    if (isSym(value)) return new CborTag(this.base + CborTreeTag.symbol, value.name);
    if (isAddressAtom(value)) return new CborTag(this.base + CborTreeTag.address, value.text);
    return new CborTag(this.base + CborTreeTag.quantity, [value.value, value.unit]);
  }

  /** Aligned to its element size (a category's codes too), so an aligned input reads it in place. */
  column(column: Column): CborTag | CborAligned {
    canonicalColumn(column);
    if (column instanceof CategoryColumn)
      return new CborTag(this.base + CborTreeTag.category, [column.dict, cborColumnEncoder(column.codes)]);
    return cborColumnEncoder(column)!;
  }
}

// ---------------------------------------------------------------------------------------------------------------
// Decoding

/** The content of a node tag, for the walk. */
class NodeMap {
  constructor(readonly map: Record<string, unknown>) {}
}

/** What the tag hook gives for a known tag over content that does not read; the walk reports it with its path. */
class Malformed {
  constructor(readonly why: string) {}
}

const isMap = (v: unknown): v is Record<string, unknown> =>
  typeof v === 'object' &&
  v !== null &&
  Object.getPrototypeOf(v) === Object.prototype &&
  !Array.isArray(v) &&
  !isAtomObject(v);

/** Whether a float view holds a NaN: one may carry a payload, which making it canonical would write into the input. */
function hasNaN(view: Float32Array | Float64Array): boolean {
  for (let i = 0; i < view.length; i++) if (Number.isNaN(view[i])) return true;
  return false;
}

/** The tag hook: the block's tags and the typed arrays; the columns it makes are noted (a byte string is bytes). */
function tagDecoder(base: number, input: Uint8Array, made: WeakSet<object>): CborTagDecoder {
  return (tag, content) => {
    if (tag >= 64 && tag <= 87) {
      const refused = CborRefusedTypedArrayTags.get(tag);
      if (refused) throw new Error(`A typed array of ${refused} (tag ${tag}): no column holds it`);
      let column: unknown;
      try {
        column = cborColumnDecoder(tag, content);
      } catch (e) {
        return new Malformed(`a typed array: ${(e as Error).message}`);
      }
      if (column === undefined) throw new Error(`Tag ${tag} is no typed array`);
      // never written into the input: the tree makes NaN canonical in a column it owns
      if ((column instanceof Float32Array || column instanceof Float64Array) && column.buffer === input.buffer) {
        if (hasNaN(column)) column = column.slice();
      }
      made.add(column as object);
      return column;
    }
    switch (tag - base) {
      case CborTreeTag.node:
        return isMap(content) ? new NodeMap(content) : new Malformed('a node (a map under the node tag)');
      case CborTreeTag.symbol:
        return typeof content === 'string' ? sym(content) : new Malformed('a symbol');
      case CborTreeTag.quantity: {
        if (!Array.isArray(content) || content.length !== 2) return new Malformed('a quantity');
        const [value, unit] = content;
        if (typeof value !== 'number' || typeof unit !== 'string' || !UnitPattern.test(unit))
          return new Malformed('a quantity');
        return quantity(value, unit);
      }
      case CborTreeTag.address: {
        // relative text too: its holder resolves it
        const pattern = typeof content === 'string' ? parseAddress(content, { relative: true }).pattern : undefined;
        return pattern ? addressAtomOf(pattern) : new Malformed('an address');
      }
      case CborTreeTag.category: {
        if (!Array.isArray(content) || content.length !== 2) return new Malformed('a category column');
        const [dict, codes] = content;
        if (!Array.isArray(dict) || !dict.every((d) => typeof d === 'string') || !(codes instanceof Int32Array))
          return new Malformed('a category column');
        try {
          const column = categoryFromCodes(dict, codes);
          made.add(column);
          return column;
        } catch {
          return new Malformed('a category column (a code out of its dictionary)');
        }
      }
    }
    throw new Error(`Tag ${tag} is unknown to the tree (its block starts at ${base})`);
  };
}

/** CBOR's nesting per tree level: a node's tag, its map and its children's array. */
const MaxCborDepth = 4 * MaxDepth + 16;

const ErrorCodes = {
  syntax: 'repr.codec.cbor.syntax',
  tag: 'repr.codec.cbor.tag',
  duplicate_key: 'repr.codec.cbor.duplicate_key',
  key_type: 'repr.codec.cbor.key_type',
} as const;

function decodeTree(base: number, data: Uint8Array): Decoded {
  const made = new WeakSet<object>();
  let value: unknown;
  try {
    value = decodeCbor(data, { tags: tagDecoder(base, data, made), integerKeys: false, maxDepth: MaxCborDepth });
  } catch (e) {
    if (!(e instanceof CborError)) throw e;
    if (e.kind === 'depth')
      return { issues: [issueOf(TreeIssues, 'repr.tree.depth_exceeded', `Nested deeper than ${MaxDepth} levels`)] };
    return {
      issues: [issueOf(CborIssues, ErrorCodes[e.kind], 'Not a CBOR tree', { offset: e.offset, hint: e.reason })],
    };
  }
  const issues: Issue[] = [];
  const node = decodeNode(value, [], issues, 1, { made, base });
  return issues.length ? { issues } : { node, issues };
}

/** The walk's context: the columns the decoder made, the block's base. */
interface Walk {
  readonly made: WeakSet<object>;
  readonly base: number;
}

type Stack = (string | number)[];
type Code = keyof typeof TreeIssues.codes;
function report(issues: Issue[], code: Code, path: TreePath, message: string, hint?: string) {
  issues.push(issueOf(TreeIssues, code, message, { path: [...path], hint }));
}

function tooDeep(depth: number, path: Stack, issues: Issue[]) {
  if (depth <= MaxDepth) return false;
  if (!issues.some((i) => i.code === 'repr.tree.depth_exceeded'))
    report(issues, 'repr.tree.depth_exceeded', path, `Nested deeper than ${MaxDepth} levels`);
  return true;
}

function decodeNode(value: unknown, path: Stack, issues: Issue[], depth: number, ctx: Walk): Node {
  if (tooDeep(depth, path, issues)) return { kind: '' };
  if (value instanceof Malformed) {
    report(issues, 'repr.tree.value.tag', path, `A malformed tag: not ${value.why}`);
    return { kind: '' };
  }
  if (!(value instanceof NodeMap) || typeof value.map.kind !== 'string') {
    report(
      issues,
      'repr.tree.node.shape',
      path,
      'A node must be a map with a string `kind` under the node tag',
      `the node tag ${ctx.base} (this codec's tagBase) over { kind, … }`,
    );
    return { kind: '' };
  }
  const map = value.map;
  const { kind, id, params, custom, children, args, remarks } = map;
  for (const key of Object.keys(map)) {
    // CBOR's undefined (f7) is no value: a node key holding it is not left out silently
    if (NodeKeys.has(key) && map[key] === undefined) {
      report(issues, 'repr.tree.value.shape', [...path, key], 'Not a value (undefined)');
      continue;
    }
    if (!NodeKeys.has(key))
      report(
        issues,
        'repr.tree.node.shape',
        [...path, key],
        'Not a node key',
        'kind, id, params, custom, children, args, remarks',
      );
  }
  const word = KindPattern.test(kind as string);
  // an operator node is a data form by its kind, with `args` or without: no id, no children (one issue, this one)
  const misfit = !word && isOperatorKind(kind as string) && (id !== undefined || children !== undefined);
  if (!word && !isOperatorKind(kind as string))
    report(issues, 'repr.tree.node.kind', [...path, 'kind'], 'Not a kind', KindHint);
  else if (misfit)
    report(
      issues,
      'repr.tree.node.shape',
      [...path, id !== undefined ? 'id' : 'children'],
      'An operator node has no id and no children',
      'an operator form holds args and params only',
    );
  const node: {
    kind: string;
    id?: string;
    params?: ValueRecord;
    custom?: ValueRecord;
    children?: Node[];
    args?: Value[];
    remarks?: Remark[];
  } = { kind: kind as string };
  if (id !== undefined) {
    if (typeof id !== 'string' || !IdPattern.test(id))
      report(issues, 'repr.tree.node.id', [...path, 'id'], 'Not an id', IdHint);
    else node.id = id;
  }
  for (const [key, v] of [
    ['params', params],
    ['custom', custom],
  ] as const) {
    if (v === undefined) continue;
    if (!isMap(v)) report(issues, 'repr.tree.node.shape', [...path, key], `\`${key}\` must be a record (a map)`);
    else {
      path.push(key);
      node[key] = decodeRecord(v, path, issues, depth, ctx);
      path.pop();
    }
  }
  if (children !== undefined) {
    if (!Array.isArray(children))
      report(issues, 'repr.tree.node.shape', [...path, 'children'], '`children` must be a list of nodes');
    else {
      path.push('children', 0);
      const out: Node[] = new Array(children.length);
      for (let i = 0; i < children.length; i++) {
        path[path.length - 1] = i;
        out[i] = decodeNode(children[i], path, issues, depth + 1, ctx);
      }
      path.length -= 2;
      node.children = out;
    }
  }
  if (args !== undefined) {
    if (!Array.isArray(args) || (!misfit && (node.id !== undefined || node.children !== undefined)))
      report(
        issues,
        'repr.tree.node.shape',
        [...path, 'args'],
        '`args` must be a list of values, on a node without id or children',
      );
    else if (args.length) {
      path.push('args', 0);
      const out: Value[] = new Array(args.length);
      for (let i = 0; i < args.length; i++) {
        path[path.length - 1] = i;
        out[i] = decodeValue(args[i], path, issues, depth + 1, ctx);
      }
      path.length -= 2;
      node.args = out;
    }
  }
  if (remarks !== undefined) {
    const read = readRemarks(
      remarks,
      [...path, 'remarks'],
      issues,
      (d, at) => decodeRecord(d, [...at], issues, depth + 1, ctx),
      (d, at) => {
        if (!(d instanceof Malformed)) return false;
        report(issues, 'repr.tree.value.tag', at, `A malformed tag: not ${d.why}`);
        return true;
      },
    );
    if (read?.length) node.remarks = read;
  }
  return node;
}

function decodeRecord(
  value: Record<string, unknown>,
  path: Stack,
  issues: Issue[],
  depth: number,
  ctx: Walk,
): ValueRecord {
  const out: Record<string, Value> = {};
  for (const key of Object.keys(value)) {
    if (isReservedKey(key))
      report(issues, 'repr.tree.value.reserved_key', [...path, key], 'A reserved key', 'kind, __proto__, $…');
    else {
      path.push(key);
      out[key] = decodeValue(value[key], path, issues, depth, ctx);
      path.pop();
    }
  }
  return out;
}

function decodeValue(value: unknown, path: Stack, issues: Issue[], depth: number, ctx: Walk): Value {
  switch (typeof value) {
    case 'string':
    case 'number':
    case 'bigint':
    case 'boolean':
      return value;
  }
  if (value === null) return null;
  if (value instanceof Malformed) {
    report(issues, 'repr.tree.value.tag', path, `A malformed tag: not ${value.why}`);
    return null;
  }
  if (isAtomObject(value)) return value;
  if (isColumn(value) && ctx.made.has(value)) return value;
  // a byte string (a column is a tag the decoder made): bytes, owning the decoder's copy
  if (value instanceof Uint8Array) return bytes(value);
  if (value instanceof NodeMap) return decodeNode(value, path, issues, depth + 1, ctx);
  if ((Array.isArray(value) || isMap(value)) && tooDeep(depth + 1, path, issues)) return null;
  if (Array.isArray(value)) {
    path.push(0);
    const out: Value[] = new Array(value.length);
    for (let i = 0; i < value.length; i++) {
      path[path.length - 1] = i;
      out[i] = decodeValue(value[i], path, issues, depth + 1, ctx);
    }
    path.pop();
    return out;
  }
  if (isMap(value)) return decodeRecord(value, path, issues, depth + 1, ctx);
  // `undefined` and the simple values CBOR has and the tree has not
  report(issues, 'repr.tree.value.shape', path, 'Not a value');
  return null;
}

/** A CBOR codec with its tag block and prefix: typed columns of every type, whatever the language. */
export function cborCodec(options: CborOptions = {}): Codec<Uint8Array> {
  const base = checkTagBase(options.tagBase ?? DefaultCborTagBase);
  const selfDescribe = options.selfDescribe ?? true;
  const encoder = new Encoder(base);
  return {
    id: 'cbor',
    output: 'binary',
    typedColumns: true,
    elides: false,
    encode: (node: Node) => encodeCbor(encoder.node(node), { selfDescribe }),
    decode: (data: Uint8Array, _options?: DecodeOptions) => decodeTree(base, data),
  };
}

/** The CBOR codec with the default tag block and the self-describe prefix. */
export const CborCodec: Codec<Uint8Array> = cborCodec();
