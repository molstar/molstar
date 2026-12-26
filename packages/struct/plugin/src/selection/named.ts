/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { NamedSelection } from './model.js';
import type { Address, Ref } from './types.js';

// Named selections: found by name, and as a session keeps them (plugin › Selection › Named).

/** The one of this name, in the case it was saved in first: languages read a name in any. */
export function findNamed(list: readonly NamedSelection[], name: string): NamedSelection | undefined {
  const lower = name.toLowerCase();
  return list.find((n) => n.name === name) ?? list.find((n) => n.name.toLowerCase() === lower);
}

/**
 * A name's target on the structures there are now: one made again (a preset, a unit cell, all its models) by those made
 * of it, one closed as it was (it is no longer there).
 */
export function namedNow(named: NamedSelection, now: (ref: Ref) => readonly Ref[]): NamedSelection {
  const { structures, select } = named.target;
  if (!Array.isArray(structures)) return named;
  const as = (ref: Ref) => {
    const refs = now(ref);
    return refs.length ? refs : [ref];
  };
  if (structures.every((ref) => as(ref)[0] === ref)) return named;
  const per = 'per' in select && Object.entries(select.per).flatMap(([ref, a]) => as(ref).map((r) => [r, a] as const));
  return {
    ...named,
    target: {
      ...named.target,
      structures: [...new Set(structures.flatMap(as))],
      ...(per ? { select: { per: Object.fromEntries(per) } } : {}),
    },
  };
}

/** A structure as a session writes it: a lone `ref` goes through its map of refs and ids, both ways. */
interface SavedRef {
  readonly ref: Ref;
}

export interface SavedNamed {
  readonly name: string;
  readonly structures?: readonly SavedRef[];
  /** One for all its structures, or each its own. */
  readonly select?: Address;
  readonly per?: readonly { readonly of: SavedRef; readonly select: Address }[];
}

export function toSaved({ name, target }: NamedSelection): SavedNamed {
  const { structures, select } = target;
  return {
    name,
    ...(Array.isArray(structures) ? { structures: structures.map((ref: Ref) => ({ ref })) } : {}),
    ...('per' in select
      ? { per: Object.entries(select.per).map(([ref, a]) => ({ of: { ref }, select: a })) }
      : { select }),
  };
}

export function fromSaved({ name, structures, select, per }: SavedNamed): NamedSelection {
  return {
    name,
    target: {
      ...(structures ? { structures: structures.map((s) => s.ref) } : {}),
      select: per ? { per: Object.fromEntries(per.map((p) => [p.of.ref, p.select])) } : select!,
    },
  };
}
