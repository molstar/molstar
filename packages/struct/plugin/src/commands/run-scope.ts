/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Who asked for a run and what it may read (plugin › Commands › Runner): the order of the origins, and the scope of a run
// inside another, never more than the one it stands in.

import type { RunScope, StructOrigin, StructRunOptions } from './types.js';

/**
 * Who asked for a run, as the runner reads it (plugin › Commands › Runner): its scope's origin, else its own, else a
 * person's. A command reads its options' origin through this, never the raw option (a run with none is a person's).
 */
export function runOrigin(options: Pick<StructRunOptions, 'origin' | 'scope'> | undefined): StructOrigin {
  return options?.scope?.origin ?? options?.origin ?? 'person';
}

/** How much an origin may read: a file's or a link's least, a person's or the host's most. */
export function scopeRank(origin: StructOrigin): number {
  return origin === 'file' || origin === 'link' ? 0 : origin === 'url' ? 1 : 2;
}

/** How deep in a chain of behaviors (plugin › Behaviors › Origin). */
export const depthOf = (scope: RunScope) => (typeof scope.depth === 'number' ? scope.depth : 0);

/** Whether `a` may do less than `b`: a lower rank; on a tie, deeper in a chain of behaviors (plugin › Behaviors › Origin). */
export function narrower(a: RunScope, b: RunScope): boolean {
  const ra = scopeRank(a.origin);
  const rb = scopeRank(b.origin);
  return ra < rb || (ra === rb && depthOf(a) > depthOf(b));
}

/**
 * The scope of a run that asked for `asked` inside `standing` (plugin › Commands › Runner, An inner run): what it asked
 * for where that is no more than `standing`, else `standing`; a link's stays the link's. Of the hosts a person allowed,
 * inside a scope that reads less than a person's only those `standing` has too.
 */
export function innerScope(asked: RunScope | undefined, standing: RunScope): RunScope {
  if (!asked || asked === standing || standing.origin === 'link') return standing;
  const [a, s] = [scopeRank(asked.origin), scopeRank(standing.origin)];
  const { origin, allowedHosts, ...rest } = asked;
  // nothing asked beside the origin it stands in: the same object, by which a group knows its runs
  if (a > s || (origin === standing.origin && !allowedHosts && !Object.keys(rest).length)) return standing;
  const kept = standing.allowedHosts;
  const hosts =
    s < scopeRank('person') && allowedHosts instanceof Set
      ? new Set([...allowedHosts].filter((h) => kept instanceof Set && kept.has(h)))
      : allowedHosts;
  const depth = Math.max(depthOf(asked), depthOf(standing));
  return { origin, ...rest, ...(hosts !== undefined ? { allowedHosts: hosts } : {}), ...(depth ? { depth } : {}) };
}

/**
 * What a run's or a group's options ask for: a scope, else an origin's own (an origin alone is its scope too). A link's
 * is a link's, whatever scope it is given.
 */
export const asks = ({ origin, scope }: Pick<StructRunOptions, 'origin' | 'scope'>): RunScope | undefined => {
  if (scope && (origin !== 'link' || scope.origin === 'link')) return scope;
  return origin === undefined ? undefined : { ...scope, origin };
};
