/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { DefaultCanvasEffects } from '@molstar/graphics/canvas3d/effects/default';
import type { PluginRegistryEntry } from '@molstar/engine/spec';

/**
 * The post-processing effects of the canvas (`PluginContext.canvas3dEffects`): SSAO, shadows, outlines, bloom, DOF,
 * antialiasing and sharpening. Without it the canvas draws none, their settings kept for when an entry lists them
 */
export const DefaultEffects: PluginRegistryEntry = { canvas3d: { effects: DefaultCanvasEffects } };
