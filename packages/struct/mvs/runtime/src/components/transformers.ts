/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { StateTransformer } from '@molstar/core/state';
import { ObjProvider } from '@molstar/engine/state/formats/shape/obj';
import { PlyProvider } from '@molstar/engine/state/formats/shape/ply';
import { VtpProvider } from '@molstar/engine/state/formats/shape/vtp';
import { StructureSurroundings } from './surroundings.js';

/**
 * What MolViewSpec's scenes are made with that an application may not have itself: every loaded transformer of the
 * runtime's namespace (a new one needs no list), its surroundings, whose id is an engine's, and the mesh formats it
 * reads whether or not they are registered. What a session holding such a scene needs to open again.
 */
export function mvsTransformers(): StateTransformer[] {
  return [
    ...StateTransformer.getAll().filter((t) => t.id.startsWith('mvs.')),
    StructureSurroundings,
    ...[ObjProvider, PlyProvider, VtpProvider].flatMap((f): readonly StateTransformer[] => f.transformers ?? []),
  ];
}
