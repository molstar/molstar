/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { int32ToFloatBits } from '../center-group.js';
import { ChunkedArray } from '@molstar/core/data/util';
import { createLodCover } from '../lod-cover.js';
import { Spheres } from './spheres.js';

// avoiding namespace lookup improved performance in Chrome (Aug 2020)
const caAdd4 = ChunkedArray.add4;

export interface SpheresBuilder {
  add(x: number, y: number, z: number, group: number): void;
  /**
   * `base`: the spheres every `base`-th of a whole's; `dimension`: their layout's (`Spheres.fromPositionGroup`);
   * `isCoverKept`: their levels as large as covers as much of a view (`LodCover`), in a spatial order
   */
  getSpheres(base?: number, dimension?: number, isCoverKept?: boolean): Spheres;
}

export namespace SpheresBuilder {
  export function create(initialCount = 2048, chunkSize = 1024, spheres?: Spheres): SpheresBuilder {
    // center xyz and group per item, the geometry's array (`PositionGroupStride`), reused where given
    const positionGroup = ChunkedArray.create(
      Float32Array,
      4,
      chunkSize,
      spheres ? spheres.positionGroup.ref.value.array : initialCount,
    );

    return {
      add: (x: number, y: number, z: number, group: number) => {
        // the group as its bits (`rgb32f-i32`: exact past 2^24)
        caAdd4(positionGroup, x, y, z, int32ToFloatBits(group));
      },
      getSpheres: (base?: number, dimension?: number, isCoverKept?: boolean) => {
        const array = ChunkedArray.compactTrimmed(positionGroup) as Float32Array;
        const count = positionGroup.elementCount;
        const cover = isCoverKept ? createLodCover(array, count) : undefined;
        return Spheres.fromPositionGroup(array, count, spheres, base, dimension, cover);
      },
    };
  }
}
