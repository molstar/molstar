/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// What the programs of merged objects culled on the GPU read, past a merged object's own values

import { StorageBufferSpec } from '../compute.js';
import { DefineSpec, UniformSpec, type Values } from './schema.js';

/**
 * Merged objects culled on the GPU (`dCulled`, WebGPU, `merged-culler.ts`): drawn from indirect records whose first
 * instances index the culler's regions of instance indices (`sCulledIndices`), the instances' data read from storage by
 * those (`sCulledData`, `CulledData`) in place of the instanced attributes, which can't follow an index (the program's
 * vertex inputs filled by a generated reader, `webgpu/culled.ts`)
 */
export const CulledSchema = {
  sCulledIndices: StorageBufferSpec('u32', 'read', ['dCulled']),
  sCulledData: StorageBufferSpec('vec4<f32>', 'read', ['dCulled']),
  dCulled: DefineSpec('boolean'),
  /**
   * a page store's instances (`paged-cull.ts`): `sCulledIndices` the regions' pose slots (an instance's at
   * `instance_index`), `sCulledData` the segments and the composed poses (a slot each, its store index its `aInstance`)
   */
  dCulledPaged: DefineSpec('boolean'),
  /**
   * a page store's bands taken by each part's distance (`LodFadeBy` group, fragment: `levelBandAt`), where a stage the
   * object draws has one; without, the draws as without bands by part
   */
  dLevelBand: DefineSpec('boolean'),
  /**
   * a page store's copies' markers (`MergedInstanceSource.paged.copyMarkers`): two words a copy, its marker or its
   * block's offset, then the blocks' bytes; a copy's instance its marker by them, not by its store index's
   */
  sCopyMarkers: StorageBufferSpec('u32', 'read', ['dCopyMarkers']),
  dCopyMarkers: DefineSpec('boolean'),
  /**
   * a page store's copies' own layers (`MergedInstanceSource.paged.copyLayers`): two words a copy's kind (overpaint,
   * transparency, clipping, emissive, substance, wiggle), a value's or a block's by store index, then their bytes; a copy's
   * instance its layer by them where its copy has one, not by its store index's
   */
  sCopyLayers: StorageBufferSpec('u32', 'read', ['dCopyLayers']),
  dCopyLayers: DefineSpec('boolean'),
  /**
   * small surfaces in the vertex arena drawn several by one draw (`IsoClasses`), a draw of a class by `uIsoClass` 1: its
   * vertices read the arena's triangles (`isoIndices`) of their instance's surface, the index buffer bound too
   */
  dIsoClasses: DefineSpec('boolean'),
  sIsoClassTriangles: StorageBufferSpec('u32', 'read', ['dIsoClasses']),
  /**
   * items (quads: spheres, points; a tube's points) drawn several members by one draw, a draw of a class by
   * `uIsoClass` 1: its items its instance's member's from its first, past its count none (`segmentClassItems`); no
   * storage buffer more (a surface's `dIsoClasses` binds its triangles)
   */
  dItemClasses: DefineSpec('boolean'),
  uIsoClass: UniformSpec('i', undefined, 'draw'),
} as const;
export type CulledValues = Values<typeof CulledSchema>;

/** The instanced attributes culled programs read from `sCulledData` (`CulledData`), not as vertex inputs */
export const CulledAttributes = ['aTransform', 'aInstance', 'aSegment'] as const;
