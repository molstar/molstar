/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A model's matrix as its transform decorators hold it (plugin › Tools › Move): read at start (the handles' model), the
// rest of the move area in its lazy chunk (`area-run.ts`).

import { Mat4 } from '@molstar/core/math/linear-algebra';
import type { PluginContext } from '@molstar/engine/context';
import { TransformParticleList } from '@molstar/engine/state/transforms/particles/transform';
import { Particle, type ParticleList } from '@molstar/model/model/particles/particle-list';
import { type PlacedKind, placementOfNode } from '../../engine/decorators.js';
import type { Ref } from '../../models/scene-types.js';
import { shapeMatrix } from '../shape/index.js';
import { PlacedVolume } from '../volume/placed.js';
import type { MoveKind } from './area.js';

const PlacedParticles: PlacedKind = {
  transformer: TransformParticleList,
  centroidOf: (l: ParticleList) => Particle.getBoundary(l).sphere.center,
};

const placed = (engine: PluginContext, kind: Exclude<MoveKind, 'shape'>, ref: Ref) =>
  placementOfNode(engine, ref, kind === 'volume' ? PlacedVolume : kind === 'particles' ? PlacedParticles : undefined);

/** A model's matrix now, from the file's coordinates (identity when not moved). */
export const matrixNow = (engine: PluginContext, kind: MoveKind, ref: Ref): Mat4 =>
  kind === 'shape' ? shapeMatrix(engine, ref) : placed(engine, kind, ref).matrix;

/** The matrix it was loaded with: where its MolViewSpec document put it, else the identity (a shape's is its own). */
export const matrixLoaded = (engine: PluginContext, kind: MoveKind, ref: Ref): Mat4 =>
  kind === 'shape' ? Mat4.identity() : placed(engine, kind, ref).loaded;
