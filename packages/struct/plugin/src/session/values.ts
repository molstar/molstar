/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A cell's params as repr values and back (plugin › Session › Data): the parameter definitions' JSON spelling (a
// mapped choice `{ name, params }`, a color an integer, a vector a list), typed arrays as columns. What JSON lacks:
// - an absent value (`undefined`) is left out (a list's item is `null`): opening completes it to its default;
// - a value reference (`PD.ValueRef`: `{ ref, getValue }`) is `{ ref }`, the ref through the ref ↔ id map; the engine
//   binds `getValue` again when it builds the cell;
// - an asset (`{ kind: 'url' | 'file', id, … }`) is `{ _asset: <session asset id> }`, the asset in the `assets` level;
// - a record key `kind`, a reserved one or one starting with `_` is written with one more `_` in front (repr keeps
//   `kind` for nodes), so `_asset` never meets a key of the params;
// - a function is not a value: dropped, said once (an engine bug where it is a default).

import { type Column, isColumn, type Value } from '@molstar/core/repr/tree';
import type { Asset } from '@molstar/core/util/assets';
import { idToRef, refToId } from './ref-id.js';

export const AssetKey = '_asset';

export interface EncodeContext {
  /** The session asset id an engine asset is written as. */
  asset(asset: Asset): string;
  /** A value that is not one (a function, a class instance's lost part), at `path`. */
  dropped(path: string, why: string): void;
}

export interface DecodeContext {
  /** The engine asset a session asset id names (`undefined`: missing). */
  asset(id: string): unknown;
  /** A ref the id came from; a new one for an id that does not decode. */
  ref(id: string): string;
}

const escapeKey = (k: string) =>
  k.startsWith('_') || k === 'kind' || k === '__proto__' || k.startsWith('$') ? `_${k}` : k;
const unescapeKey = (k: string) => (k.startsWith('_') ? k.slice(1) : k);

export function isAsset(v: unknown): v is Asset {
  if (!v || typeof v !== 'object') return false;
  const a = v as { kind?: unknown; id?: unknown };
  return (a.kind === 'url' || a.kind === 'file') && typeof a.id === 'string' && ('url' in a || 'name' in a);
}

function isPlainRecord(v: object): boolean {
  const proto = Object.getPrototypeOf(v);
  return proto === Object.prototype || proto === null;
}

/** A JS value of a param as a repr value; `undefined` for a value left out. */
export function encodeValue(v: unknown, ctx: EncodeContext, path = ''): Value | undefined {
  if (v === undefined) return undefined;
  if (v === null || typeof v === 'string' || typeof v === 'number' || typeof v === 'boolean' || typeof v === 'bigint')
    return v;
  if (typeof v === 'function') {
    ctx.dropped(path, 'a function');
    return undefined;
  }
  if (isColumn(v as Value)) return v as Column;
  if (v instanceof Uint8ClampedArray) return new Uint8Array(v);
  if (v instanceof ArrayBuffer) return new Uint8Array(v.slice(0));
  if (Array.isArray(v)) return v.map((x, i) => encodeValue(x, ctx, `${path}/${i}`) ?? null);
  if (typeof v !== 'object') return undefined;
  if (isAsset(v)) return { [AssetKey]: ctx.asset(v) };
  const o = v as Record<string, unknown>;
  if (typeof o.ref === 'string' && typeof o.getValue === 'function') return { ref: refToId(o.ref) };
  if (!isPlainRecord(o)) ctx.dropped(path, 'an object of a class: its own fields kept');
  const keys = Object.keys(o);
  // a lone `ref` record is a value reference written by a session: the same map both ways
  if (keys.length === 1 && keys[0] === 'ref' && typeof o.ref === 'string') return { ref: refToId(o.ref) };
  const out: Record<string, Value> = {};
  for (const k of keys) {
    const x = encodeValue(o[k], ctx, `${path}/${k}`);
    if (x !== undefined) out[escapeKey(k)] = x;
  }
  return out;
}

/** A repr value back as the param's JS value. */
export function decodeValue(v: Value, ctx: DecodeContext): unknown {
  if (v === null || typeof v !== 'object') return v;
  if (isColumn(v)) return v;
  if (Array.isArray(v)) return v.map((x) => decodeValue(x, ctx));
  const o = v as Record<string, Value>;
  const keys = Object.keys(o);
  if (keys.length === 1 && keys[0] === AssetKey && typeof o[AssetKey] === 'string') return ctx.asset(o[AssetKey]);
  if (keys.length === 1 && keys[0] === 'ref' && typeof o.ref === 'string') return { ref: ctx.ref(o.ref) };
  const out: Record<string, unknown> = {};
  for (const k of keys) out[unescapeKey(k)] = decodeValue(o[k], ctx);
  return out;
}

/** A param name as the session writes it (its key escaped as a record's). */
export const paramKey = escapeKey;

/** The ref an id names on open: the decoded one, else a new one from `fresh`. */
export function refOfId(id: string, fresh: () => string): string {
  return idToRef(id) ?? fresh();
}
