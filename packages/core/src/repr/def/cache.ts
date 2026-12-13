/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The cache of instances across calls (_spec/definitions.md "Expansion", The cache): the caller's, keyed by the
// language's id and version, then by an instance's key (its def's expanded hash, its arguments' and its overrides');
// two generations, so what the last call used survives a call and the rest is dropped. Never persisted: the keys are
// no stored hash.

import type { SkeletonNode } from '../schema/skeleton.js';
import type { Address, Node } from '../tree/index.js';

/** An instance built once, placed at every use with its key. */
export interface Entry {
  /** The instance after its overrides, with the body root's id: each place gives it the use's id. */
  readonly node: Node;
  /** Its root before its overrides (a chain's applied): what a use's own params overlay before the root ops replay. */
  readonly pre: Pick<Node, 'params' | 'custom' | 'remarks'>;
  /** The overrides' ops applied at its root, as written, in order (replayed over a use's own params and remarks). */
  readonly rootOps: readonly Node[];
  /**
   * Its skeleton after its overrides: the names its def exposes (`instance.exposes`, id paths from its root) and those
   * of the instances nested in it, where an override's ops left them.
   */
  readonly skeleton: SkeletonNode;
  /** Its deepest nesting of uses, itself counted. */
  readonly nesting: number;
  /** Its placed values. */
  readonly placed: number;
  /** The absolute refs inside it, by their text: judged in the derived tree it sits in. */
  readonly refs: ReadonlyMap<string, Address>;
  /** What expansion says of it, at each place it sits (warnings). */
  readonly said: readonly {
    readonly code: 'repr.def.set' | 'repr.def.ref' | 'repr.def.unresolved';
    readonly message: string;
  }[];
}

class Generations {
  current = new Map<string, Entry>();
  previous = new Map<string, Entry>();
}

/** Instances kept across `expand` calls: the caller's, never persisted (`expandCache()`). */
export interface ExpandCache {
  /** How many instances it keeps, across its languages. */
  readonly size: number;
}

class Cache implements ExpandCache {
  readonly languages = new Map<string, Generations>();
  get size() {
    let n = 0;
    for (const g of this.languages.values()) n += g.current.size + g.previous.size;
    return n;
  }
}

/** A cache of instances for `ExpandOptions.cache`. */
export function expandCache(): ExpandCache {
  return new Cache();
}

/** One call's view of the instances: the cache's generation for its language, or a map of its own. */
export class Instances {
  private readonly g: Generations;

  constructor(cache: ExpandCache | undefined, language: { readonly id: string; readonly version: string }) {
    if (!(cache instanceof Cache)) {
      this.g = new Generations();
      return;
    }
    const key = `${language.id}\u0000${language.version}`;
    let g = cache.languages.get(key);
    if (!g) cache.languages.set(key, (g = new Generations()));
    // a new generation: what this call uses moves into it, the rest goes at its end
    g.previous = g.current;
    g.current = new Map();
    this.g = g;
  }

  get(key: string): Entry | undefined {
    const hit = this.g.current.get(key);
    if (hit) return hit;
    const old = this.g.previous.get(key);
    if (old) this.g.current.set(key, old);
    return old;
  }

  set(key: string, e: Entry) {
    this.g.current.set(key, e);
  }

  /** The call's end: what it did not use is dropped. */
  close() {
    this.g.previous = new Map();
  }
}
