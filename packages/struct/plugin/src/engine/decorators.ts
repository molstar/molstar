/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { PluginContext } from '@molstar/plugin/context';
import type { Ref } from '../models/scene-types.js';

/**
 * Where what hangs from a structure is: under its last decorator (a conformation transform, inserted the first time it
 * is moved, takes the structure's children under it), else the structure itself. Components, streamed density and
 * whatever else moves with the structure are made and found there.
 */
export function decoratedParent(engine: PluginContext, structure: Ref): Ref {
  const state = engine.state.data;
  let ref = structure;
  for (;;) {
    const children = state.tree.children.get(ref);
    let next: Ref | undefined;
    if (children) {
      for (const c of children.values()) {
        if (state.cells.get(c)?.transform.transformer.definition.isDecorator) next = c;
      }
    }
    if (!next) return ref;
    ref = next;
  }
}
