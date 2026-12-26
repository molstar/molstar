/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Parts laid out (`_spec` §5): lists opened, each structure with what is inside it, what stands beside them in one list
// for all. Pure: a function of what was loaded stays where it stands until there is something loaded.

import { notAPart, type Part, type PartNode, refuse, type StructureInfo } from '../parts.js';
import { type Read, readSource } from './source.js';

type PartFunction = (s: StructureInfo) => Part;
export type Item = PartNode | PartFunction;
type StructurePart = Extract<PartNode, { kind: 'structure' }>;

export interface LaidStructure {
  /** Its name in the document: the same while its source is. */
  readonly name: string;
  readonly part: StructurePart;
  /** The page's name of it. */
  readonly ref?: string;
  readonly read?: Read;
  /** Why it cannot be read. */
  readonly problem?: { readonly code: string; readonly message: string };
  readonly inside: readonly Item[];
}

export interface Layout {
  readonly structures: readonly LaidStructure[];
  readonly beside: readonly Item[];
}

/** A list's parts in order, nothing left out as nothing: grouping never matters. */
export function flat(part: Part, out: Item[] = []): Item[] {
  if (Array.isArray(part)) for (const p of part as readonly Part[]) flat(p, out);
  else if (part) out.push(part as Item);
  return out;
}

/** The parts of what a function returned: it may be anything, and no structure (what it is a function of is one). */
export function flatOf(returned: unknown): Item[] {
  const why = notAPart(returned);
  if (why) throw refuse(why);
  const items = flat(returned as Part);
  if (items.some((i) => typeof i !== 'function' && i.kind === 'structure'))
    throw refuse('A function of a structure returns what is said of it, not another structure: put that one beside');
  return items;
}

/** A short name of a text: 32 bits, as good as a page's few structures need. */
function hashOf(text: string): string {
  let h = 0x811c9dc5;
  for (let i = 0; i < text.length; i++) h = Math.imul(h ^ text.charCodeAt(i), 0x01000193) >>> 0;
  return h.toString(36);
}

export function layOut(parts: readonly Part[]): Layout {
  const structures: LaidStructure[] = [];
  const beside: Item[] = [];
  const names = new Set<string>();
  for (const item of flat(parts)) {
    if (typeof item === 'function' || item.kind !== 'structure') {
      beside.push(item);
      continue;
    }
    const inside = flat(item.inside as Part);
    if (inside.some((i) => typeof i !== 'function' && i.kind === 'structure'))
      throw refuse("A structure is beside another, not in it: mount(element, structure('1cbs'), structure('1cbr'))");
    const { source } = item;
    let read: Read | undefined;
    let problem: LaidStructure['problem'];
    try {
      read = readSource(source);
    } catch (e) {
      problem = { code: (e as { code: string }).code, message: (e as Error).message };
    }
    const ref = typeof source === 'string' || source.ref === undefined ? undefined : String(source.ref);
    let name = `${ref ?? 's'}-${hashOf(read?.key ?? JSON.stringify(source))}`;
    if (names.has(name) || (ref !== undefined && structures.some((s) => s.ref === ref))) {
      const message =
        ref === undefined
          ? "Two structures are of one source, and only the first is shown. Name each: structure({ entry: '1cbs', ref: 'left' }, …)"
          : `Two structures have the ref '${ref.slice(0, 40)}', and only the first is shown: a name of its own each`;
      problem = { code: 'struct.parts.twins', message };
      name = `${name}-${structures.length}`;
    }
    names.add(name);
    structures.push({
      name,
      part: item,
      inside,
      ...(ref === undefined ? {} : { ref }),
      ...(read ? { read } : {}),
      ...(problem ? { problem } : {}),
    });
  }
  return { structures, beside };
}

/**
 * The parts as they are now: a page's data changed in place later is another update. Bytes, files and functions by
 * identity.
 */
export function copied<T>(v: T): T {
  if (typeof v !== 'object' || v === null) return v;
  if (Array.isArray(v)) return v.map(copied) as T;
  const proto = Object.getPrototypeOf(v);
  if (proto !== null && Object.getPrototypeOf(proto) !== null) return v;
  const out: Record<PropertyKey, unknown> = {};
  for (const k of Reflect.ownKeys(v)) out[k] = copied((v as Record<PropertyKey, unknown>)[k]);
  return out as T;
}

/** Two values of a page alike: data by value, a function by itself. */
export function isSame(a: unknown, b: unknown): boolean {
  if (Object.is(a, b)) return true;
  if (typeof a !== 'object' || typeof b !== 'object' || !a || !b) return false;
  const [x, y] = [Object.entries(a), b as Record<string, unknown>];
  return x.length === Object.keys(y).length && x.every(([k, v]) => k in y && isSame(v, y[k]));
}
