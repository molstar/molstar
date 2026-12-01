/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// v5's properties nodes (plugin › Loading › Hierarchy): a model's and a structure's custom-properties decorators, made
// by every load. A property is set as a param update of its node, so its undo is one too: v5's transformers set a
// property the params no longer name back to its defaults (it was never set through the node).

import type { StateTransform } from '@molstar/core/state';
import type { PluginContext } from '@molstar/plugin/context';

/** The two decorators' transformer ids. */
export const ModelPropertiesId = 'ms-plugin.custom-model-properties';
export const StructurePropertiesId = 'ms-plugin.custom-structure-properties';

/** Whether a transform is one of v5's properties nodes. */
export function isPropertiesNode(t: StateTransform | undefined): boolean {
  const id = t?.transformer.id;
  return id === ModelPropertiesId || id === StructurePropertiesId;
}

/**
 * A model's or a structure's properties node: its decorator child, looked for through the decorators above it (a
 * conformation transform a move or a superposition inserted after it, taking the structure's children). None when the
 * tree has none (MVS, an older session).
 */
export function propertiesNodeOf(engine: PluginContext, ref: string): StateTransform | undefined {
  const tree = engine.state.data.tree;
  let at = ref;
  for (;;) {
    if (!tree.transforms.has(at)) return undefined;
    let next: string | undefined;
    for (const c of tree.children.get(at).values()) {
      const t = tree.transforms.get(c);
      if (isPropertiesNode(t)) return t;
      if (t.transformer.definition.isDecorator) next = c;
    }
    if (next === undefined) return undefined;
    at = next;
  }
}
