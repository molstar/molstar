/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { DefaultPasses as Passes } from '@molstar/graphics/canvas3d/passes/default-passes';
import type { PluginRegistryEntry } from '@molstar/plugin/spec';

/**
 * The optional passes of the canvas's context (`PluginContext.canvas3dPasses`): WBOIT, DPOIT, the volume pass, the clip
 * ghost, illumination, multi-sampling. Without it each falls back as an unsupported one does: blended transparency,
 * volumes at full resolution, no clip ghost, no illumination or multi-sampling (their settings kept)
 */
export const DefaultPasses: PluginRegistryEntry = { canvas3d: { passes: Passes } };
