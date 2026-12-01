/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The five canvas helpers and their eight options (the package's `_spec`, Plugin part): the one module of the plugin
// part that reaches the graphics layer's scenes, so a test replaces it.

import type { DebugHelper } from '@molstar/graphics/canvas3d/helper/debug-registry';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { Scene } from '@molstar/graphics/gl/scene';
import { type DebugOptions, DebugOptionParams } from './options.js';
import { BoundingSphereHelper } from '../bounding-sphere-helper.js';
import { ClipObjectHelper } from '../clip-object-helper.js';
import { DirectVolumeHelper } from '../direct-volume-helper.js';
import { ImageHelper } from '../image-helper.js';
import { MeshHelper } from '../mesh-helper.js';

export { DebugOptionParams, type DebugOptions };

/** The registry names of the helpers. */
export const DebugHelperNames = ['bounding-sphere', 'clip-object', 'mesh', 'image', 'direct-volume'] as const;

/** A canvas's five helpers by registry name, over its context and scene. */
export function makeHelpers(
  ctx: GraphicsContext,
  parent: Scene,
  props: DebugOptions,
): readonly (readonly [string, DebugHelper])[] {
  return [
    ['bounding-sphere', new BoundingSphereHelper(ctx, parent, props)],
    ['clip-object', new ClipObjectHelper(ctx, parent, props)],
    ['mesh', new MeshHelper(ctx, parent, props)],
    ['image', new ImageHelper(ctx, parent, props)],
    ['direct-volume', new DirectVolumeHelper(ctx, parent, props)],
  ] as const;
}
