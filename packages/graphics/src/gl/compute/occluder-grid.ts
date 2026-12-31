/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Vec2 } from '@molstar/core/math/linear-algebra/3d/vec2';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { Clip } from '@molstar/core/util/clip';
import { ValueCell } from '@molstar/core/util/value-cell';
import { ClipStorageVec4s } from '../clip-storage.js';
import { TextureSpec, UniformSpec, type Values } from '../renderable/schema.js';
import type { Texture } from '../texture.js';

/**
 * An occluder grid (`OccluderGrid`) as the programs read it (WebGPU, `occluder_grid_wgsl`): its cells in a 2d texture,
 * the slices along z side by side
 */
export const OccluderGridSchema = {
  tGrid: TextureSpec('texture', 'r', 'float', 'nearest'),
  uGridMin: UniformSpec('v3'),
  uGridMax: UniformSpec('v3'),
  uGridDims: UniformSpec('v3'),
  /** the slices a row of the texture has */
  uGridColumns: UniformSpec('f'),
  /** the distances from the camera plane its content is drawn at (near, far) */
  uGridRange: UniformSpec('v2'),
  /**
   * its object's clip objects (`clip_storage_wgsl`: `ClipStorageVec4s` vec4s each, `uClipCount` of them): what they
   * remove hides nothing, as the object draws it; uniforms, so a cut moved (a drag) uploads no grid again
   */
  uClipCount: UniformSpec('i'),
  uClipData: UniformSpec('v4[]', undefined, 'object', Clip.MaxObjectCount * ClipStorageVec4s),
};
export type OccluderGridValues = Values<typeof OccluderGridSchema>;

/** Those of no grid, `texture` bound in its place */
export function createOccluderGridValues(texture: Texture): OccluderGridValues {
  return {
    tGrid: ValueCell.create(texture),
    uGridMin: ValueCell.create(Vec3()),
    uGridMax: ValueCell.create(Vec3()),
    uGridDims: ValueCell.create(Vec3()),
    uGridColumns: ValueCell.create(1),
    uGridRange: ValueCell.create(Vec2()),
    uClipCount: ValueCell.create(0),
    uClipData: ValueCell.create(new Array<number>(Clip.MaxObjectCount * ClipStorageVec4s * 4).fill(0)),
  };
}
