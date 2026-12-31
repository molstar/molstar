/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Mat4 } from '@molstar/core/math/linear-algebra';
import { Vec2 } from '@molstar/core/math/linear-algebra/3d/vec2';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { Clip } from '@molstar/core/util/clip';
import { ValueCell } from '@molstar/core/util/value-cell';
import {
  ClipStorageVec4s,
  type ClipStorageValues,
  getStorageClipVersion,
  packStorageClipObjects,
} from '@molstar/graphics/gl/clip-storage';
import { createOccluderGridValues, type OccluderGridValues } from '@molstar/graphics/gl/compute/occluder-grid';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import {
  getOccluderGrid,
  getSceneOccluder,
  type OccluderGrid,
  type OccluderObject,
  type SceneOccluder,
  usesOccluderGrid,
} from '@molstar/graphics/gl/occluder-grid';
import type { ObjectSignature } from '@molstar/graphics/gl/precompile';
import type { Scene } from '@molstar/graphics/gl/scene';
import type { Texture } from '@molstar/graphics/gl/texture';

/**
 * What the visible objects of `scene` hide by their content (`getSceneOccluder`). `every`, `layerScale`: as there
 */
export function getVisibleOccluder(scene: Scene, every: boolean, layerScale?: number): SceneOccluder | undefined {
  // only of an object wholly opaque (no alpha, x-ray or transparent parts): what transparent content covers is seen
  const hiding: OccluderObject[] = [];
  for (const r of scene.renderables) {
    if (!r.state.visible || !r.state.opaque) continue;
    if (r.values.uAlpha.ref.value < 1 || r.values.transparencyAverage.ref.value > 0) continue;
    // being moved (a drag's preview transform): its grid at rest is not where it is drawn
    if (!Mat4.isIdentity(r.values.uObjectTransform.ref.value)) continue;
    hiding.push(r as unknown as OccluderObject);
  }
  return getSceneOccluder(hiding, every, layerScale);
}

/**
 * Whether frames of `scene` (and `objects` to come) with `props` may have an occluder: an object, shown or not, has a
 * grid. Planned and drawn by it, a frame has the program planned for it also where the grid hides nothing now
 * (`getVisibleOccluder`)
 */
export function sceneMayHaveOccluder(
  graphics: GraphicsContext,
  scene: Scene,
  props: { readonly occluderGrid: boolean },
  objects?: readonly ObjectSignature[],
): boolean {
  if (!props.occluderGrid || !usesOccluderGrid(graphics)) return false;
  return (
    !!objects?.some((o) => o.occluderGrid) || scene.renderables.some((r) => getOccluderGrid(r.state) !== undefined)
  );
}

/**
 * The occluder of a view's frame (`SceneOccluder`), its grid's cells in a texture (WebGPU): the depth pyramid is primed
 * from it (`HiZPass.setOccluder`), illumination dims by it the rays that run hidden (`TracingPass`)
 */
export class FrameOccluder {
  /** as loaded last (`load`): the cells of these are kept, for what reads them each frame */
  readonly values: OccluderGridValues;

  private readonly texture: Texture;
  private occluder?: SceneOccluder;
  /** the grid in the texture */
  private uploaded?: OccluderGrid;
  /** the slices' atlas of the last grid uploaded: of the next where the same size */
  private atlas?: Float32Array;
  /** the rows of the atlas an update wrote (`[start, end)` pairs), a scratch */
  private readonly rows: number[] = [];
  /** the object whose clip objects are packed, and their version */
  private packedOf?: ClipStorageValues;
  private packedVersion = '';
  private readonly packed = new Float32Array(Clip.MaxObjectCount * ClipStorageVec4s * 4);

  /** What the next `load` is of; none: `current` is undefined */
  set(occluder: SceneOccluder | undefined) {
    this.occluder = occluder;
  }

  get current(): SceneOccluder | undefined {
    return this.occluder;
  }

  /** The values of `current`, its cells uploaded where they changed */
  load(): OccluderGridValues {
    const { occluder, values: v } = this;
    if (!occluder) return v;
    const { grid, clip, range } = occluder;
    const [nx, ny, nz] = grid.dimensions;
    const columns = Math.ceil(Math.sqrt(nz));
    this.upload(grid, columns);
    ValueCell.update(v.uGridMin, Vec3.copy(v.uGridMin.ref.value, grid.min));
    ValueCell.update(v.uGridMax, Vec3.copy(v.uGridMax.ref.value, grid.max));
    ValueCell.update(v.uGridDims, Vec3.set(v.uGridDims.ref.value, nx, ny, nz));
    ValueCell.updateIfChanged(v.uGridColumns, columns);
    const [near, far] = range;
    ValueCell.update(v.uGridRange, Vec2.set(v.uGridRange.ref.value, near, Math.min(far, 1e30)));
    // its clip objects packed where they changed (a cut moved: a frame's few floats); its versions of the object packed
    // last (another object's cells can be of the same versions)
    const version = clip ? getStorageClipVersion(clip) : '';
    if (clip !== this.packedOf || version !== this.packedVersion) {
      this.packedOf = clip;
      this.packedVersion = version;
      const data = v.uClipData.ref.value;
      const count = clip ? packStorageClipObjects(clip, this.packed) : 0;
      for (let k = 0; k < data.length; ++k) data[k] = this.packed[k];
      ValueCell.update(v.uClipData, data);
      ValueCell.updateIfChanged(v.uClipCount, count);
    }
    return v;
  }

  /** The slices along z side by side, `columns` a row */
  private upload(grid: OccluderGrid, columns: number) {
    const last = this.uploaded;
    if (last === grid) return;
    this.uploaded = grid;
    const [nx, ny, nz] = grid.dimensions;
    const width = columns * nx;
    const height = Math.ceil(nz / columns) * ny;
    const { density, update } = grid;
    // the last's array where of the same size (a view's steps: a grid each, of millions of cells)
    const isKept = this.atlas?.length === width * height;
    // an update of the grid uploaded last (its array written in place): its cells' rows alone (a view's step: a few
    // tiles' of millions of cells), not the atlas again
    if (
      isKept &&
      update &&
      last?.density === density &&
      last.version === update.from &&
      this.texture.loadRows !== undefined
    ) {
      const atlas = this.atlas!;
      const { boxes } = update;
      const { rows } = this;
      rows.length = 0;
      for (let k = 0; k < boxes.length; k += 6) {
        const [x0, y0, z0, x1, y1, z1] = boxes.subarray(k, k + 6);
        for (let z = z0; z < z1; ++z) {
          const ox = (z % columns) * nx;
          const oy = Math.floor(z / columns) * ny;
          for (let y = y0; y < y1; ++y) {
            const from = (z * ny + y) * nx;
            atlas.set(density.subarray(from + x0, from + x1), (oy + y) * width + ox + x0);
          }
          rows.push(oy + y0, oy + y1);
        }
      }
      this.texture.loadRows({ array: atlas, width, height }, mergeRows(rows));
      return;
    }
    const atlas = isKept ? this.atlas!.fill(0) : (this.atlas = new Float32Array(width * height));
    for (let z = 0; z < nz; ++z) {
      const ox = (z % columns) * nx;
      const oy = Math.floor(z / columns) * ny;
      for (let y = 0; y < ny; ++y) {
        const from = (z * ny + y) * nx;
        atlas.set(density.subarray(from, from + nx), (oy + y) * width + ox);
      }
    }
    this.texture.load({ array: atlas, width, height });
  }

  dispose() {
    this.texture.destroy();
  }

  constructor(graphics: GraphicsContext) {
    this.texture = graphics.resources.texture('image-float32', 'r', 'float', 'nearest');
    this.values = createOccluderGridValues(this.texture);
  }
}

/** `rows` (`[start, end)` pairs, in any order) sorted, those that overlap or touch merged */
function mergeRows(rows: readonly number[]) {
  const pairs: [number, number][] = [];
  for (let k = 0; k < rows.length; k += 2) pairs.push([rows[k], rows[k + 1]]);
  pairs.sort((a, b) => a[0] - b[0]);
  const merged: number[] = [];
  for (const [start, end] of pairs) {
    const n = merged.length;
    if (n > 0 && start <= merged[n - 1]) merged[n - 1] = Math.max(merged[n - 1], end);
    else merged.push(start, end);
  }
  return merged;
}
