/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Where a behavior's occurrence comes from (plugin › Behaviors): the scope of the run that caused it and the chain's
// depth. The registry re-exports these.

import { narrower } from '../commands/run-scope.js';
import type { RunScope } from '../commands/types.js';

/** Where an occurrence comes from: the scope of the run that caused it (its origin) and the chain's depth. */
export interface Source {
  readonly scope: RunScope;
  readonly depth: number;
}

/** A change made outside any run: the host's (the UI theme, a port). */
export const HostSource: Source = { scope: { origin: 'host' }, depth: 0 };
/** A person's gesture (a pointer, a key): what the pointer events are emitted with. */
export const PersonScope: RunScope = { origin: 'person' };
export const PersonSource: Source = { scope: PersonScope, depth: 0 };

export function sourceOf(scope: RunScope | undefined): Source {
  if (scope === PersonScope) return PersonSource;
  return scope ? { scope, depth: typeof scope.depth === 'number' ? scope.depth : 0 } : HostSource;
}

/** Both at once: the scope that may do less, the deeper depth (what a later run of either takes). */
export function narrowest(a: Source | undefined, b: Source): Source {
  if (!a) return b;
  const scope = narrower(b.scope, a.scope) ? b.scope : a.scope;
  return { scope, depth: Math.max(a.depth, b.depth) };
}
