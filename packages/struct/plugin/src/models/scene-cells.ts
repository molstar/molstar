/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The cells around a root node (plugin › Volumes, plugin › Particles): the plumbing it alone hangs from, and the
// decorators between it and its children. Imported by the volume and particle runs (lazy chunks) and the particles
// model (its targets' decorator): what a minimal composition loads first carries none of it.

import type { PluginContext } from '@molstar/plugin/context';
import type { Ref } from './scene-types.js';

/**
 * The topmost cell only `ref` hangs from (a map's or a list's data and parse cells, plumbing), so removing a root node
 * leaves nothing of it behind; a parent with other children, or a structure, stays.
 */
export function ownChain(engine: PluginContext, ref: Ref): Ref {
  const { tree, cells } = engine.state.data;
  let at = ref;
  for (;;) {
    const parent = cells.get(at)?.transform.parent;
    if (parent === undefined || parent === tree.root.ref || (tree.children.get(parent)?.size ?? 0) !== 1) return at;
    if (cells.get(parent)?.obj?.type.name === 'Structure') return at;
    at = parent;
  }
}

/** The cell a node's children hang from: the node's last decorator (a transform, custom properties, targets). */
export function tipOf(engine: PluginContext, ref: Ref): Ref {
  const { cells, tree } = engine.state.data;
  let at = ref;
  for (;;) {
    let next: Ref | undefined;
    tree.children.get(at)?.forEach((c) => {
      if (next === undefined && cells.get(c)?.transform.transformer.definition.isDecorator) next = c;
    });
    if (next === undefined) return at;
    at = next;
  }
}

/** The node's decorator of `transformer` (an id) between it and its children, if any. */
export function decoratorOf(engine: PluginContext, ref: Ref, transformer: string): Ref | undefined {
  const { cells, tree } = engine.state.data;
  let at = ref;
  for (;;) {
    let next: Ref | undefined;
    tree.children.get(at)?.forEach((c) => {
      if (next === undefined && cells.get(c)?.transform.transformer.definition.isDecorator) next = c;
    });
    if (next === undefined) return undefined;
    if (cells.get(next)!.transform.transformer.id === transformer) return next;
    at = next;
  }
}
