/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The session's encodings and the archive (plugin › Session › Archive): JSON by default, MessagePack when a column is
// large, S-expressions for inspection and tests (never a file); the archive a zip of `session.json` (or
// `session.msgpack`) and `assets/<id>`, compressed formats stored as they are. Reading sniffs the bytes: a zip, a
// MessagePack map, else text.

import { isColumn, type Node, visitTree } from '@molstar/core/repr/tree';
import { JsonCodec } from '@molstar/core/repr/codecs/json';
import { MsgPackCodec } from '@molstar/core/repr/codecs/msgpack';
import { printSexpr } from '@molstar/core/repr/codecs/sexpr';
import type { RuntimeContext } from '@molstar/core/task';
import { unzip, zip } from '@molstar/core/util/zip/zip';
import { archiveLimits, checkArchive } from '../security/bounds.js';
import type { SecurityBounds } from '../security/default-bounds.js';
import type { SecurityRefusal } from '../security/codes.js';
import type { AssetEntry } from './write.js';

/** The session language's codecs: JSON by default, MessagePack for large columns, S-expressions for inspection. */
export const sessionCodecs = {
  json: {
    encode: (session: Node): string => JsonCodec.encode(session),
    decode: (text: string) => JsonCodec.decode(text),
  },
  msgpack: {
    encode: (session: Node): Uint8Array => MsgPackCodec.encode(session),
    decode: (bytes: Uint8Array) => MsgPackCodec.decode(bytes),
  },
  sexpr: { print: (session: Node): string => printSexpr(session) },
} as const;

/** Whether a column of the tree passes `bytes` (MessagePack keeps it typed and compact). */
export function hasLargeColumn(root: Node, bytes: number): boolean {
  let large = false;
  const look = (v: unknown) => {
    if (large || v === null || typeof v !== 'object') return;
    if (isColumn(v as never)) {
      if ((v as { byteLength?: number }).byteLength! > bytes || (v as unknown[]).length * 8 > bytes) large = true;
      return;
    }
    for (const x of Array.isArray(v) ? v : Object.values(v)) look(x);
  };
  visitTree(root, (n) => {
    look(n.params);
  });
  return large;
}

/** Held files that compress little: stored, not deflated. */
const Stored = /\.(gz|zip|png|jpe?g|webp|mp4|webm|bcif|mspk)$/i;

export const SessionEntry = { json: 'session.json', msgpack: 'session.msgpack' } as const;

/** The archive's bytes: the tree and each held asset. */
export async function writeArchive(
  runtime: RuntimeContext,
  tree: Uint8Array,
  encoding: 'json' | 'msgpack',
  assets: Iterable<AssetEntry>,
): Promise<Uint8Array> {
  const files: Record<string, Uint8Array<ArrayBuffer>> = {
    [SessionEntry[encoding]]: tree as Uint8Array<ArrayBuffer>,
  };
  const stored = new Set<string>();
  for (const a of assets) {
    if (!a.bytes) continue;
    const name = `assets/${a.id}`;
    files[name] = a.bytes as Uint8Array<ArrayBuffer>;
    const fileName = typeof a.params.name === 'string' ? a.params.name : '';
    if (Stored.test(fileName) || a.params.encoding === 'binary') stored.add(name);
  }
  return new Uint8Array(await zip(runtime, files, stored));
}

export type Sniffed = 'zip' | 'msgpack' | 'text';

/** What the bytes are: a zip (`PK`), a MessagePack map (its first byte), else text. */
export function sniff(bytes: Uint8Array): Sniffed {
  if (bytes.length >= 2 && bytes[0] === 0x50 && bytes[1] === 0x4b) return 'zip';
  const b = bytes[0];
  if (b !== undefined && ((b >= 0x80 && b <= 0x8f) || b === 0xde || b === 0xdf)) return 'msgpack';
  return 'text';
}

/** An archive's entries, within the session's bounds (read from its central directory before anything inflates). */
export async function readArchive(
  runtime: RuntimeContext,
  bytes: Uint8Array,
  bounds: SecurityBounds,
  maxHeldBytes: number,
): Promise<{ refused: SecurityRefusal } | { entries: Record<string, Uint8Array> }> {
  const limits = archiveLimits(bounds, 'session', maxHeldBytes);
  const listed = await checkArchive(runtime, bytes, limits);
  if ('refused' in listed) return { refused: listed.refused };
  const buffer = bytes.buffer.slice(bytes.byteOffset, bytes.byteOffset + bytes.byteLength) as ArrayBuffer;
  const out = await unzip(runtime, buffer, false, { maxEntries: limits.maxEntries, maxBytes: limits.maxBytes });
  const entries: Record<string, Uint8Array> = {};
  for (const [name, v] of Object.entries(out)) if (v instanceof Uint8Array) entries[name] = v;
  return { entries };
}
