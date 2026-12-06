/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { Tensor } from '../linear-algebra/tensor.js';

/** The side of a brick, in cells */
export const FieldBrickSize = 8;

/**
 * A 3d field kept only in some bricks of `FieldBrickSize`³ cells (the band about an iso level, the rest never read): a
 * kept brick's cells are contiguous in the data, `x` slowest and `z` fastest (`((x & 7) << 6) | ((y & 7) << 3) | (z & 7)`
 * from the brick's offset)
 */
export interface FieldBricks {
  /** Bricks per axis, `⌈dimension / 8⌉` */
  readonly dim: ArrayLike<number>;
  /** Per brick (`x + y · dim[0] + z · dim[0] · dim[1]`): the data offset of its first cell, -1 where not kept */
  readonly table: Int32Array;
  /** The bricks kept */
  readonly count: number;
}

export namespace FieldBricks {
  /** The table's index of the brick holding cell `x, y, z` */
  export function index(bricks: FieldBricks, x: number, y: number, z: number) {
    const { dim } = bricks;
    return (x >> 3) + (y >> 3) * dim[0] + (z >> 3) * dim[0] * dim[1];
  }

  /** The offset of cell `x, y, z` in its brick's data (`x` slowest, `z` fastest) */
  export function cellOffset(x: number, y: number, z: number) {
    return ((x & 7) << 6) | ((y & 7) << 3) | (z & 7);
  }

  export function isKept(bricks: FieldBricks, bx: number, by: number, bz: number) {
    const { dim } = bricks;
    return bricks.table[bx + by * dim[0] + bz * dim[0] * dim[1]] >= 0;
  }

  /**
   * `space` (the field's dimensions) reading `data` through the bricks: `notKept` for a cell of a brick not kept. A copy,
   * so it has no strides (`Tensor.strides`): its readers go through `get`
   */
  export function getSpace(space: Tensor.Space, bricks: FieldBricks, notKept: number): Tensor.Space {
    const { table, dim } = bricks;
    const dx = dim[0],
      dxy = dim[0] * dim[1];
    const get = (data: Tensor.Data, x: number, y: number, z: number) => {
      const o = table[(x >> 3) + (y >> 3) * dx + (z >> 3) * dxy];
      return o < 0 ? notKept : data[o + cellOffset(x, y, z)];
    };
    return { ...space, get: get as Tensor.Space['get'] };
  }
}
