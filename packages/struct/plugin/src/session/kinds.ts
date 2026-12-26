/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A transformer's session kind and back (plugin › Session › Data): a module of its own, so a stub's check (eager)
// reads it without the language, which pulls repr's schema (lazy, at the first save or open).

import { KindPattern } from '@molstar/core/repr/tree/node';

/** The engine's own transformer namespace: its kinds are written bare. */
export const EngineNamespace = 'ms-plugin';

/** The language's own kinds: no transformer may be written as one. */
export const LevelKinds = [
  'session',
  'data',
  'scene',
  'look',
  'behaviors',
  'behavior',
  'sequences',
  'sequence-bands',
  'band',
  'selections',
  'named-selection',
  'camera-views',
  'saved-view',
  'view',
  'camera',
  'snapshots',
  'step',
  'assets',
  'asset',
] as const;

/** A transformer's kind: `ms-plugin.x` is `x`, `ns.x` is `ns:x`; undefined when its id is no kind. */
export function kindOfTransformer(id: string): string | undefined {
  const dot = id.indexOf('.');
  if (dot < 0) return undefined;
  const ns = id.slice(0, dot);
  const name = id.slice(dot + 1);
  const kind = ns === EngineNamespace ? name : `${ns}:${name}`;
  if (!KindPattern.test(kind) || (LevelKinds as readonly string[]).includes(kind)) return undefined;
  return kind;
}

/** A transformer id from its kind (the inverse of `kindOfTransformer`). */
export function transformerOfKind(kind: string): string {
  const colon = kind.indexOf(':');
  return colon < 0 ? `${EngineNamespace}.${kind}` : `${kind.slice(0, colon)}.${kind.slice(colon + 1)}`;
}
