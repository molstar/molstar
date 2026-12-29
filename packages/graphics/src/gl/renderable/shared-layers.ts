/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { ValueCell } from '@molstar/core/util/value-cell';
import type { DataArray } from './util.js';

/**
 * Data layers (`DataSpec`), by name, that several render objects read by the same cells (a page store's, by store
 * index): a backend holds them once for all of them (WebGPU, `layer-pages.ts`). Why: held an object, the markers of the
 * yeast cell's ten were 440 MB, their colors by particle four times that
 */
export type SharedLayers = ReadonlyMap<string, ValueCell<DataArray<any>>>;

const sets = new WeakMap<ValueCell<any>, SharedLayers>();

export namespace SharedLayers {
  /** `layers` read by several render objects: one map for all of them */
  export function declare(layers: SharedLayers) {
    for (const cell of layers.values()) sets.set(cell, layers);
  }

  /** the layers `cell` is held with, none where a render object's own */
  export function of(cell: ValueCell<any>): SharedLayers | undefined {
    return sets.get(cell);
  }
}
