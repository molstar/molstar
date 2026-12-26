/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A target in words (plugin › History, Step labels; Commands › Menu): a node by its row's name, never its ref. The one
// place: a step's label, History's target, the command menu's target field. Small, so the runner may have it.

import { sceneDisplayLabels } from '../models/scene-labels.js';
import type { SceneNode } from '../models/scene-types.js';
import type { Address, TargetInput } from '../selection/types.js';
import { isWhereData, whereWords } from '../selection/where-words.js';

/** A scene node as a step says it: its label, else its kind ("a component"); never its ref. */
export type NodeWords = (ref: string) => string;

/**
 * A scene's nodes in words (`NodeWords`), as its rows are named (a second "1CBS" is "1CBS (2)"); an unknown ref is "a
 * node".
 */
export const nodeWords =
  (scene: {
    get(ref: string): { readonly label?: string; readonly kind?: string } | undefined;
    readonly roots?: { readonly value: readonly SceneNode[] };
  }): NodeWords =>
  (ref) => {
    const n = scene.get(ref);
    const roots = scene.roots?.value;
    const root = roots && n?.label && sceneDisplayLabels(roots).get(ref);
    if (root || n?.label) return root || n!.label!;
    return n?.kind ? `a ${n.kind}` : 'a node';
  };

/** A target's text naming a node (`@ref`, `@ref: chain A`): the node said by `node`, the rest after it. */
const NodeText = /^@([^\s:]+)(?:\s*:\s*(.+))?$/;

/**
 * A target as a step says it: its text as typed ("all", "chain A", "ligand"), a node it names by its words
 * ("1cbs", "chain A of 1cbs"); a place as data by its names ("ARG 45 of chain A"); else its address's words (a keyword,
 * an address or a query as written, a node by its words, "the query" for a compiled one, "the combined selection", "the
 * picked atoms", "the selection").
 */
export function targetWords(target: TargetInput | undefined, node: NodeWords): string {
  if (typeof target === 'string') {
    const t = target.trim();
    const at = NodeText.exec(t);
    if (at) return at[2] ? `${at[2]} of ${node(at[1])}` : node(at[1]);
    return t || 'all';
  }
  if (isWhereData(target)) return whereWords(target);
  if (target?.label) return target.label;
  return target ? addressWords(target.select, node) : 'all';
}

function addressWords(a: Address, node: NodeWords): string {
  if ('all' in a) return 'all';
  if ('keyword' in a) return a.keyword;
  if ('address' in a) return a.address;
  if ('query' in a) return a.query;
  if ('node' in a) return node(a.node);
  if ('live' in a) return a.live === 'focus' ? 'the focus' : 'the selection';
  if ('around' in a) return `around ${addressWords(a.around, node)}`;
  if ('expression' in a) return 'the query';
  if ('combine' in a) return 'the combined selection';
  if ('per' in a) return 'the atoms in each structure';
  if ('bundle' in a) return 'the picked atoms';
  return 'the selection';
}
