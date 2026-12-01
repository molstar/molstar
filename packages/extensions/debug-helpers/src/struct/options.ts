/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The eight options, declared apart from the helpers (the package's `_spec`, Two entries, both lazy): the Settings
// section draws them and the command checks them without the graphics layer loaded. Same names and defaults as v5's
// `DebugHelpers` behavior.

import type { ReadonlyState } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { DebugHelpersId } from './ids.js';

export const DebugOptionParams = {
  sceneBoundingSpheres: PD.Boolean(false, {
    label: 'Scene bounding spheres',
    description: 'Show full scene bounding spheres.',
  }),
  visibleSceneBoundingSpheres: PD.Boolean(false, {
    label: 'Visible scene bounding spheres',
    description: 'Show visible scene bounding spheres.',
  }),
  objectBoundingSpheres: PD.Boolean(false, {
    label: 'Object bounding spheres',
    description: 'Show bounding spheres of visible render objects.',
  }),
  instanceBoundingSpheres: PD.Boolean(false, {
    label: 'Instance bounding spheres',
    description: 'Show bounding spheres of visible instances.',
  }),
  clipObjects: PD.Boolean(false, {
    label: 'Clip objects',
    description: 'Show clip-objects of visible render objects.',
  }),
  meshNormals: PD.Boolean(false, {
    label: 'Mesh normals',
    description: 'Show normals of visible mesh render objects.',
  }),
  imageEdges: PD.Boolean(false, { label: 'Image edges', description: 'Show edges of visible image render objects.' }),
  directVolumeEdges: PD.Boolean(false, {
    label: 'Direct volume edges',
    description: 'Show edges of visible direct-volume render objects.',
  }),
};
export type DebugOptionParams = typeof DebugOptionParams;
export type DebugOptions = PD.Values<DebugOptionParams>;

/** `plugin.models.ext['debug-helpers'].debug`: what the helpers draw now. */
export interface DebugModel {
  readonly options: ReadonlyState<DebugOptions>;
}

/** The model of a plugin whose Debug helpers part is loaded; undefined before. */
export function debugModelOf(models: { readonly ext: Readonly<Record<string, object>> }): DebugModel | undefined {
  return (models.ext[DebugHelpersId] as { debug?: DebugModel } | undefined)?.debug;
}
