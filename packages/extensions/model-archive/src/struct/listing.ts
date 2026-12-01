/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// How the PAE commands are listed (plugin › Commands, Priority and aliases): their descriptions, aliases and priority,
// the stub's and the loaded part's alike (the menu lists the stub's until the part loads, the loaded one's after).

import type { StructCommand, StructCommandContext } from '@molstar/struct-plugin';
import { hasConfidenceScore } from '@molstar/struct-plugin/models/look-facts';

type Listing = Pick<StructCommand, 'description' | 'alias' | 'priority'>;

type Scene = {
  roots: { value: readonly { id: string; kind: string }[] };
  structureData(ref: string): Parameters<typeof hasConfidenceScore>[0] | undefined;
};

type Structure = Parameters<typeof hasConfidenceScore>[0];

/** By structure: whether it has a confidence score (read once: it walks the models). */
const Confident = new WeakMap<Structure, boolean>();
/** By the scene's roots (a new list as they change): the answer, once every structure's data was there. */
const ByRoots = new WeakMap<readonly object[], boolean>();

/**
 * A predicted model (a confidence score: AlphaFold DB's, Model Archive's) is loaded: its PAE is what a person opens.
 * Read at each query: answered once per roots list, each structure's score once.
 */
function predictedLoaded(ctx: StructCommandContext): boolean {
  const scene = (ctx.models as { scene?: Scene }).scene;
  if (!scene) return false;
  const roots = scene.roots.value;
  const known = ByRoots.get(roots);
  if (known !== undefined) return known;
  let complete = true;
  let found = false;
  for (const n of roots) {
    if (n.kind !== 'structure') continue;
    const s = scene.structureData(n.id);
    if (!s) {
      complete = false;
      continue;
    }
    let c = Confident.get(s);
    if (c === undefined) Confident.set(s, (c = hasConfidenceScore(s)));
    if (c) {
      found = true;
      break;
    }
  }
  if (found || complete) ByRoots.set(roots, found);
  return found;
}

export const PaeListing = {
  fetch: {
    description: 'The predicted aligned error of a model, from AlphaFold DB or Model Archive',
    alias: ['pae', 'predicted aligned error'],
  },
  show: {
    description: 'The PAE of a predicted model, as a plot beside the structure',
    alias: ['pae', 'predicted aligned error', 'confidence'],
    // suggested while a predicted model is loaded
    priority: (ctx) => (predictedLoaded(ctx) ? 5 : 0),
  },
} as const satisfies Record<string, Listing>;
