/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { PluginContext } from '@molstar/plugin/context';
import type { Ref } from '../../models/scene-types.js';

/**
 * The structure (or model) a volume is under: density streamed for it, fetched in its frame, a region at a time (plugin
 * › Volumes › Streaming). A volume loaded on its own sits under none. Not the volume's own transform to move.
 */
export function streamedFor(engine: PluginContext, ref: Ref): Ref | undefined {
  const state = engine.state.data;
  for (let at = state.cells.get(ref)?.transform.parent; at; ) {
    const cell = state.cells.get(at);
    if (!cell) return undefined;
    const type = cell.obj?.type.name;
    // a decorator (the conformation transform a move inserts) stands for the structure above it
    if ((type === 'Structure' || type === 'Model') && !cell.transform.transformer.definition?.isDecorator) return at;
    const parent = cell.transform.parent;
    if (parent === at) return undefined;
    at = parent;
  }
  return undefined;
}
