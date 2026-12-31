/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Mat4 } from '@molstar/core/math/linear-algebra';
import type { OcclusionPyramid } from '@molstar/graphics/gl/compute/cell-cull';
import { createHiZBackRenderable, type HiZBackRenderable } from '@molstar/graphics/gl/compute/hi-z';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { Texture } from '@molstar/graphics/gl/texture';
import type { ICamera } from '../camera.js';
import type { Viewport } from '../camera/util.js';
import { HiZLevels } from './hi-z-levels.js';
import type { PassBuilder } from './pass-builder.js';

/**
 * The levels of the farthest back faces (`OcclusionPyramid.isBack`), from the packed depth illumination's thickness is
 * drawn into (WebGPU): what lies wholly before them leaves the thickness as it is
 */
export class BackLevels {
  private readonly levels: HiZLevels;
  private readonly first: HiZBackRenderable;
  private version = 0;

  /** those last built, of the last view that drew its thickness (`HiZPass.planBacks`) */
  pyramid?: OcclusionPyramid;

  getByteCount() {
    return this.levels.getByteCount();
  }

  /**
   * Builds them of the backs drawn so far with `camera`. Undefined while its programs are not made, and none left then,
   * those before drawn over. Why: a level not drawn is cleared to the far plane, before which all lies
   */
  plan(
    b: PassBuilder,
    camera: ICamera,
    viewport: Viewport,
    minLevel: number,
    packedDepth: Texture,
  ): OcclusionPyramid | undefined {
    const { width, height } = viewport;
    if (this.levels.define(width, height, minLevel)) this.pyramid = undefined;
    const { stats } = this.graphics;
    const { skippedDraws } = stats;
    this.levels.draw(b, viewport, packedDepth, this.first, 'back levels');
    if (!b.drawing) return undefined;
    if (stats.skippedDraws !== skippedDraws) {
      this.pyramid = undefined;
      return undefined;
    }

    this.version += 1;
    this.pyramid = {
      texture: this.levels.texture,
      levelCount: this.levels.all.length,
      minLevel,
      width,
      height,
      view: Mat4.copy(this.pyramid?.view ?? Mat4(), camera.view),
      projection: Mat4.copy(this.pyramid?.projection ?? Mat4(), camera.projection),
      near: camera.near,
      far: camera.far,
      version: this.version,
      // a number no other levels have (the fronts' from 0 on): no cull against others holds for these
      now: -1 - this.version,
      of: -1 - this.version,
      isSettled: false,
      isBack: true,
    };
    return this.pyramid;
  }

  destroy() {
    this.levels.destroy();
    this.first.dispose();
  }

  constructor(
    private readonly graphics: GraphicsContext,
    packedDepth: Texture,
  ) {
    this.levels = new HiZLevels(graphics, packedDepth);
    this.first = createHiZBackRenderable(graphics, packedDepth);
  }
}
