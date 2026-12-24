/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The model's assemblies in the genome chunk (_spec/resolve.md "Resolve", Assemblies): each assembly's entry and
// derived systems, and its sources' coverage carried to the next resolve inside the `Lengths` (opaque: the systems ride
// along, the key's value their content's hash, computed once when the source opens).

import { refsAsText } from '@molstar/seq-core/lang';
import { hashString } from '@molstar/core/data/util/hash-functions';
import type { Node, Value } from '@molstar/core/repr/tree';
import type { Coverage, SystemInfo } from '@molstar/seq-core/data';
import { assemblyEntry } from './assemblies.js';
import type { AssemblyEntry } from './genome.js';
import { type AssemblyBuild, lengthKey } from './model-assemblies.js';
import type { Lengths } from './model.js';

/** The systems an assembly's sources listed, by their key in a `Lengths` (opaque: they ride along with it). */
const Coverages = new WeakMap<Lengths, ReadonlyMap<string, readonly SystemInfo[]>>();
/** A coverage's systems hashed once, when the source opens (its names, lengths and aliases). */
const ContentHashes = new WeakMap<readonly SystemInfo[], number>();

function contentHash(systems: readonly SystemInfo[]): number {
  let h = ContentHashes.get(systems);
  if (h === undefined) {
    h = systems.length;
    for (const s of systems) h = (h * 31 + hashString(`${s.name}\t${s.length}\t${s.aliases?.join(',') ?? ''}`)) | 0;
    ContentHashes.set(systems, h);
  }
  return h;
}

/**
 * The assemblies' sources' coverage into `out` (what `sourceLengths` returns): each keyed by its content's hash. With
 * `data`, the sources of data over an assembly too (each by its node's address): resolve reads the names they list a
 * sequence by (`listedSystems`).
 */
export function assemblyLengths(
  assemblies: Iterable<AssemblyEntry>,
  hashes: ReadonlyMap<string, string> | undefined,
  coverage: (source: string) => Coverage | undefined,
  out: Map<string, number>,
  data: Iterable<{ readonly address: string; readonly source: string }> = [],
): void {
  const listed = new Map<string, readonly SystemInfo[]>();
  const add = (owner: string, src: string | undefined, data = false) => {
    const hash = src && hashes?.get(src);
    const c = hash ? coverage(src!) : undefined;
    // data's source: its sequences, never a whole-assembly system it lists for its coarse levels
    const systems = c && (data ? sequencesOf(c) : c.systems);
    if (!systems) return;
    const k = lengthKey(`${owner}#${src}`, hash!);
    out.set(k, contentHash(systems));
    listed.set(k, systems);
  };
  for (const a of assemblies) for (const src of [a.source, a.aliasSource]) add(a.address, src);
  for (const d of data) add(d.address, d.source, true);
  if (listed.size) Coverages.set(out, listed);
}

const Sequences = new WeakMap<Coverage, readonly SystemInfo[]>();

/** A coverage's systems less the whole-assembly systems its shapes list (`ShapeInfo.whole`), kept by the coverage. */
function sequencesOf(c: Coverage): readonly SystemInfo[] {
  let out = Sequences.get(c);
  if (!out) {
    const whole = new Set(c.shapes.flatMap((s) => (s.whole ? [s.whole.system] : [])));
    out = whole.size ? c.systems.filter((s) => !whole.has(s.name)) : c.systems;
    Sequences.set(c, out);
  }
  return out;
}

/**
 * The systems a source listed for `owner` (an assembly, or data over one) as the last `sourceLengths` carried them, and
 * their content's hash (what an entry built from them is cached by); undefined while the source has not opened.
 */
export function listedSystems(
  given: Lengths,
  sourceHashes: ReadonlyMap<string, string>,
  owner: string,
  source: string | undefined,
): { readonly systems: readonly SystemInfo[] | undefined; readonly hash: number | undefined } | undefined {
  const h = source && sourceHashes.get(source);
  const k = h ? lengthKey(`${owner}#${source}`, h) : undefined;
  return k ? { systems: Coverages.get(given)?.get(k), hash: given.get(k) } : undefined;
}

/** A param, its refs read as text (`refsAsText`). */
const p = (n: Node, key: string): Value | undefined => refsAsText(n.params?.[key]);

/** The assemblies by address, their derived systems added to the build's. */
export function resolveAssemblies(b: AssemblyBuild): Map<string, AssemblyEntry> {
  const assemblies = new Map<string, AssemblyEntry>();
  for (const at of b.data) {
    if (at.node.kind !== 'assembly') continue;
    const src = p(at.node, 'source') === undefined ? undefined : b.ref(at, 'source', ['source'])?.address;
    const alias = p(at.node, 'alias_source') === undefined ? undefined : b.ref(at, 'alias_source', ['source'])?.address;
    const coverageOf = (s: string | undefined) => listedSystems(b.given, b.sourceHashes, at.address, s);
    const c = coverageOf(src);
    const t = coverageOf(alias);
    const e = b.cached(`${at.address}|${b.key(at)}|${c?.hash ?? ''}|${t?.hash ?? ''}`, () =>
      assemblyEntry(at, src, alias, c?.systems, t?.systems),
    );
    assemblies.set(at.address, e.entry);
    for (const s of e.systems) b.systems.set(s.address, s);
    b.issues.push(...e.issues);
  }
  return assemblies;
}
