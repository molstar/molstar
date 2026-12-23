/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A behavior's settings layers (plugin › Behaviors › Layers, › Params): a layer, the person's kept ones, and how a
// layer's params merge over the one below and are checked. The registry re-exports these.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { checkArgs } from '@molstar/ui/commands/validate';
import { paramFields } from '@molstar/ui/forms/param-fields';
import type { StructBehavior } from './types.js';

/** A layer of a behavior's settings: its on/off and the params it changes. */
export interface BehaviorLayer {
  readonly enabled?: boolean;
  readonly params?: object;
}

/** The person's kept layers (`settings` under `behaviors.<id>`, plugin › Behaviors › Layers). */
export interface KeptLayers {
  read(): Readonly<Record<string, unknown>>;
  write(id: string, layer: BehaviorLayer | undefined): void;
  listen(fn: () => void): () => void;
}

export const plain = (v: unknown): v is Record<string, unknown> => !!v && typeof v === 'object' && !Array.isArray(v);

/**
 * `patch` over `base` key by key; a table (an object param) by entry, an entry's `undefined` removing it from the
 * layer, so the layer below shows again (plugin › Behaviors › Params).
 */
export function mergeParams(base: object, patch: object | undefined): object {
  if (!patch) return base;
  const out: Record<string, unknown> = { ...base };
  for (const [k, v] of Object.entries(patch)) {
    if (v === undefined) continue;
    const b = out[k];
    out[k] = plain(v) && (plain(b) || b === undefined) ? byEntry(plain(b) ? b : {}, v) : v;
  }
  return out;
}

function byEntry(base: Record<string, unknown>, patch: Record<string, unknown>): Record<string, unknown> {
  const out = { ...base, ...patch };
  for (const [k, v] of Object.entries(patch)) if (v === undefined) delete out[k];
  return out;
}

/**
 * A layer's problem under the behavior's params, as `checkArgs` says it (`params.<name>`), then the behavior's own
 * `check` (what a `Value` param holds: a table's entries).
 */
export function paramsProblem(behavior: StructBehavior<any>, params: unknown) {
  if (!plain(params)) return { field: 'params', message: '"params" takes an object.', allowed: ['an object'] };
  return checkArgs(paramFields(behavior.params as PD.Params), params, 'params.') ?? behavior.check?.(params);
}
