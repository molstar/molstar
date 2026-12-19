/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Bounds on everything a file sizes (`_spec/security.md`, Security › Bounds): each a configuration item
// (`config.security.bounds.*`), each refused with `struct.security.bound-exceeded` naming what, the bound and the
// size, before what it sizes is allocated: a JSON text is scanned before it is parsed, an archive's central directory
// read before an entry is inflated (core's `readArchiveListing`).

import { type ArchiveLimits, readArchiveListing } from '@molstar/core/data/archive';
import type { RuntimeContext } from '@molstar/core/task';
import { utf8ByteCount } from '@molstar/core/util/utf8';
import { SecurityRefusal } from './codes.js';

/** `config.security.bounds`: what a file may size. */
export interface SecurityBounds {
  /** A session tree, decoded: 256 MB. */
  readonly sessionBytes: number;
  /** A v5 session's JSON before translation: 256 MB. */
  readonly v5JsonBytes: number;
  /** Nesting depth of a tree: 512 (the tree core's reader bound). */
  readonly treeDepth: number;
  /** Nesting depth of a query: 64. */
  readonly queryDepth: number;
  /** Nodes in a session: 2,000,000. */
  readonly nodes: number;
  /** One string (a label, a title, a description), in UTF-8 bytes: 1 MB. */
  readonly stringBytes: number;
  /** Snapshots in a session: 10,000. */
  readonly snapshots: number;
  /** Issues kept for one node in one open: 100. */
  readonly issuesPerNode: number;
  /** Places kept per code in one open: the first 10. */
  readonly placesPerCode: number;
  /** An archive's entries: 1,000. */
  readonly archiveEntries: number;
  /** An archive's entries expanded together: 256 MB (a session's is `config.session.maxHeldBytes`). */
  readonly archiveBytes: number;
  /** One entry expanded: 64 MB (a data file's: 1 GB, `archiveDataEntryBytes`). */
  readonly archiveEntryBytes: number;
  /** One data file entry expanded: 1 GB. */
  readonly archiveDataEntryBytes: number;
  /** Expanded over compressed, above `archiveRatioFloor`: 200. */
  readonly archiveRatio: number;
  /** 64 KB. */
  readonly archiveRatioFloor: number;
  /** A name's length: 256. */
  readonly archiveNameLength: number;
  /** A file or data a load is given (picked, dropped, passed), before it is read: 1 GB. */
  readonly dataFileBytes: number;
}

const MB = 1024 * 1024;

export const DefaultSecurityBounds: SecurityBounds = {
  sessionBytes: 256 * MB,
  v5JsonBytes: 256 * MB,
  treeDepth: 512,
  queryDepth: 64,
  nodes: 2_000_000,
  stringBytes: MB,
  snapshots: 10_000,
  issuesPerNode: 100,
  placesPerCode: 10,
  archiveEntries: 1000,
  archiveBytes: 256 * MB,
  archiveEntryBytes: 64 * MB,
  archiveDataEntryBytes: 1024 * MB,
  archiveRatio: 200,
  archiveRatioFloor: 64 * 1024,
  archiveNameLength: 256,
  dataFileBytes: 1024 * MB,
};

/** `size` of `what` past `bound`: a coded refusal, or undefined within it (a size equal to the bound is within). */
export function checkBound(what: string, size: number, bound: number): SecurityRefusal | undefined {
  return size > bound
    ? new SecurityRefusal('struct.security.bound-exceeded', `${what}: ${size}, more than ${bound}`)
    : undefined;
}

/**
 * The archive limits of one kind of archive: a session's held files together under `heldBytes`
 * (`config.session.maxHeldBytes`), a data archive's entries up to `archiveDataEntryBytes`.
 */
export function archiveLimits(
  bounds: SecurityBounds,
  kind: 'session' | 'data',
  heldBytes = bounds.archiveBytes,
): ArchiveLimits {
  return {
    maxEntries: bounds.archiveEntries,
    maxBytes: kind === 'session' ? heldBytes : Math.max(bounds.archiveBytes, bounds.archiveDataEntryBytes),
    maxEntryBytes: kind === 'session' ? bounds.archiveEntryBytes : bounds.archiveDataEntryBytes,
    maxRatio: bounds.archiveRatio,
    ratioFloor: bounds.archiveRatioFloor,
    maxNameLength: bounds.archiveNameLength,
  };
}

/**
 * An archive's listing within its limits (EC-280: a zip bomb, traversal or duplicate names, too many entries), read
 * from the central directory before any entry is inflated; a refusal is `bound-exceeded` naming the entry and the bound.
 */
export async function checkArchive(runtime: RuntimeContext, bytes: Uint8Array, limits: ArchiveLimits) {
  const r = await readArchiveListing(runtime, bytes, limits);
  if ('refused' in r) return { refused: new SecurityRefusal('struct.security.bound-exceeded', r.refused.message) };
  return r;
}

/**
 * A JSON text within the bounds, scanned before it is parsed (EC-287): its size, its nesting depth and its longest
 * string. One pass, no allocation per token.
 */
export function checkJsonText(
  text: string,
  bounds: SecurityBounds,
  options: { what?: string; maxBytes?: number } = {},
): SecurityRefusal | undefined {
  const what = options.what ?? 'a session';
  const maxBytes = options.maxBytes ?? bounds.sessionBytes;
  // UTF-16 length bounds the UTF-8 size from below: count bytes only when it could pass
  if (text.length > maxBytes) return checkBound(`${what}'s size in characters`, text.length, maxBytes);
  const bytes = text.length * 3 > maxBytes ? utf8ByteCount(text) : text.length;
  const big = checkBound(`${what}'s size in bytes`, bytes, maxBytes);
  if (big) return big;
  let depth = 0;
  for (let i = 0, n = text.length; i < n; i++) {
    const c = text.charCodeAt(i);
    if (c === 0x22 /* " */) {
      const start = i;
      for (i++; i < n; i++) {
        const d = text.charCodeAt(i);
        if (d === 0x5c /* \ */) i++;
        else if (d === 0x22) break;
      }
      // characters bound bytes from below, three bytes a character from above: count only when it could be past
      const chars = i - start - 1;
      if (chars * 3 > bounds.stringBytes) {
        const r = checkBound('a string in bytes', utf8ByteCount(text.slice(start + 1, i)), bounds.stringBytes);
        if (r) return r;
      }
    } else if (c === 0x7b /* { */ || c === 0x5b /* [ */) {
      if (++depth > bounds.treeDepth) return checkBound(`${what}'s nesting depth`, depth, bounds.treeDepth);
    } else if (c === 0x7d /* } */ || c === 0x5d /* ] */) depth--;
  }
  return undefined;
}

/**
 * A decoded tree within the bounds (a MessagePack session, an MVS tree): its depth, its node count and its strings,
 * walked without recursion; `children` names the field that holds a node's children (a session's tree), else every
 * object and array counts as a node.
 */
export function checkTree(
  root: unknown,
  bounds: SecurityBounds,
  options: { what?: string; depth?: number; children?: string } = {},
): SecurityRefusal | undefined {
  const what = options.what ?? 'a session';
  const maxDepth = options.depth ?? bounds.treeDepth;
  const stack: [unknown, number][] = [[root, 1]];
  let nodes = 0;
  while (stack.length) {
    const [v, d] = stack.pop()!;
    if (typeof v === 'string') {
      if (v.length * 3 > bounds.stringBytes) {
        const r = checkBound('a string in bytes', utf8ByteCount(v), bounds.stringBytes);
        if (r) return r;
      }
      continue;
    }
    if (v === null || typeof v !== 'object') continue;
    if (d > maxDepth) return checkBound(`${what}'s nesting depth`, d, maxDepth);
    const isNode = options.children === undefined || Object.hasOwn(v as object, options.children);
    if (isNode && ++nodes > bounds.nodes) return checkBound(`${what}'s nodes`, nodes, bounds.nodes);
    const values = Array.isArray(v) ? v : Object.values(v as object);
    for (const x of values)
      if (x !== null && typeof x === 'object') stack.push([x, d + 1]);
      else if (typeof x === 'string') stack.push([x, d]);
  }
  return undefined;
}

/**
 * A session's (or a v5 session's) raw size, before it is decoded or inflated: the bytes as read, or a declared size
 * (a header's, a held file's). Why first: decoding allocates what the bound is for.
 */
export function checkRawSize(
  size: number | Uint8Array,
  bounds: SecurityBounds,
  options: { what?: string; maxBytes?: number } = {},
): SecurityRefusal | undefined {
  const n = typeof size === 'number' ? size : size.byteLength;
  return checkBound(`${options.what ?? 'a session'}'s size in bytes`, n, options.maxBytes ?? bounds.sessionBytes);
}

/** The number of snapshots a session holds, within its bound. */
export function checkSnapshots(count: number, bounds: SecurityBounds): SecurityRefusal | undefined {
  return checkBound("a session's snapshots", count, bounds.snapshots);
}

/** A query's nesting depth, within its bound. */
export function checkQueryDepth(depth: number, bounds: SecurityBounds): SecurityRefusal | undefined {
  return checkBound("a query's nesting depth", depth, bounds.queryDepth);
}

/**
 * The issues one open keeps (`issuesPerNode`, `placesPerCode`): past them an issue is counted, not kept, so a hostile
 * file cannot fill the log. `add` answers whether to keep it; `dropped` counts the rest for one summary line.
 */
export class IssueBudget {
  private readonly perNode = new Map<string, number>();
  private readonly perCode = new Map<string, Set<string>>();
  dropped = 0;

  constructor(private readonly bounds: Pick<SecurityBounds, 'issuesPerNode' | 'placesPerCode'>) {}

  add(issue: { code: string; source?: string }): boolean {
    const source = issue.source ?? '';
    const n = this.perNode.get(source) ?? 0;
    let places = this.perCode.get(issue.code);
    if (!places) this.perCode.set(issue.code, (places = new Set()));
    const newPlace = !places.has(source);
    if (n >= this.bounds.issuesPerNode || (newPlace && places.size >= this.bounds.placesPerCode)) {
      this.dropped++;
      return false;
    }
    this.perNode.set(source, n + 1);
    places.add(source);
    return true;
  }
}
