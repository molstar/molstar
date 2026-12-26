/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the `particles` feature registers with the engine (plugin › Particles), a chunk of its own: the engine's opt-in
// particles registry (the formats' readers, the representations, their themes, the list transforms, tiles, the frames'
// animation), at the first use. The formats themselves are listed from the start, by their declarations (`index.ts`).

import type { StateTransformer } from '@molstar/core/state';
import type { PluginContext } from '@molstar/engine/context';
import { ParticleActions, ParticleFormats, ParticlesRegistry } from '@molstar/engine/particles-registry';
import type { DataFormatProvider } from '@molstar/engine/state/formats/provider';
import { type LazyEnginePart, lazyEnginePart } from '../../extensions/lazy-part.js';

/** Everything of the particles registry but its formats, whose names are registered already. */
export function particlesPart(engine: PluginContext): LazyEnginePart {
  return lazyEnginePart(engine, async () => ({ registry: ParticlesRegistry.filter((e) => e !== ParticleFormats) }));
}

/** The reader of a declared format. */
export function particleReader(name: string): DataFormatProvider {
  return ParticleFormats.formats!.find((f) => f.name === name)!;
}

/** What particle cells are made with, a session's kinds: the list's own transforms, then what its readers say. */
export const ParticleTransformers: readonly StateTransformer[] = [
  ...(ParticleActions.actions as readonly StateTransformer[]),
  ...ParticleFormats.formats!.flatMap((f) => f.transformers ?? []),
];
