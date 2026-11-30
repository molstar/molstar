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

/** A predicted model (a confidence score: AlphaFold DB's, Model Archive's) is loaded: its PAE is what a person opens. */
function predictedLoaded(ctx: StructCommandContext): boolean {
  const scene = (ctx.models as { scene?: Scene }).scene;
  if (!scene) return false;
  return scene.roots.value.some((n) => {
    if (n.kind !== 'structure') return false;
    const s = scene.structureData(n.id);
    return !!s && hasConfidenceScore(s);
  });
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
