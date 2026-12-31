/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Vec4 } from '@molstar/core/math/linear-algebra';
import type { Color } from '@molstar/core/util/color';
import { ValueCell } from '@molstar/core/util';
import { type DataArray, createDataArray } from './util.js';
import type { GaussianSplatsValues } from './gaussian-splats.js';

/** Channels summed apart: the components of the light's target */
export const MaxLightChannels = 4;
/** Floats a splat of its amplitudes (`tSplatDensity`): one a channel */
export const SplatDensityStride = MaxLightChannels;

/** What a channel's sum is seen as: none at `window[0]` (of the channel's scale), all of `color` from `window[1]` on */
export interface LightChannel {
  readonly window: readonly [number, number] | readonly number[];
  readonly color: Color;
}

/** How the sums of splats that add light are shown (`GaussianSplatsValues.splatLight`), read by the light's pass */
export interface SplatLightLook {
  readonly channels: readonly LightChannel[];
}

export const NoLight: SplatLightLook = { channels: [] };

/** No amplitudes of their own (the splats' opacities the first channel's): one element, a data array is never empty */
export const NoSplatDensity: DataArray<Float32Array> = createDataArray(1, SplatDensityStride, Float32Array);

/** Cells a side of the grids `estimateLightScale` sums on */
const GridSize = 32;
/** Splats it reads at most: every n-th above, each for n */
const MaxEstimated = 16384;
/** `(2π)^1.5`: a Gaussian's integral over its amplitude and scales */
const GaussianIntegral = (2 * Math.PI) ** 1.5;

/**
 * About the most light along the three axes of the `count` splats, per channel (1 where a channel has none): on a coarse
 * grid across each axis, a splat as a round one of its volume. `positionGroup` four floats a splat, `getSplat` writes
 * its amplitudes into `density` and returns the product of its scales
 */
export function estimateLightScale(
  out: Vec4,
  positionGroup: ArrayLike<number>,
  count: number,
  getSplat: (i: number, density: Vec4) => number,
) {
  Vec4.set(out, 0, 0, 0, 0);
  const step = Math.max(1, Math.ceil(count / MaxEstimated));
  const min = [Infinity, Infinity, Infinity];
  const max = [-Infinity, -Infinity, -Infinity];
  for (let i = 0; i < count; i += step) {
    for (let k = 0; k < 3; ++k) {
      const v = positionGroup[i * 4 + k];
      if (v < min[k]) min[k] = v;
      if (v > max[k]) max[k] = v;
    }
  }
  const density = Vec4();
  const grids = [0, 1, 2].map(() => new Float64Array(GridSize * GridSize * MaxLightChannels));
  const cells = [0, 1, 2].map((k) => Math.max((max[k] - min[k]) / GridSize, 0));
  for (let i = 0; i < count; i += step) {
    const volume = getSplat(i, density);
    const sigma = Math.cbrt(volume);
    if (!(sigma > 0) || !Number.isFinite(sigma)) continue;
    for (let k = 0; k < 3; ++k) {
      const u = (k + 1) % 3;
      const v = (k + 2) % 3;
      // a cell of no size (splats in a plane, one splat): the splat's own
      const cu = cells[u] || sigma;
      const cv = cells[v] || sigma;
      // widened to the cell: its light kept, as in a pixel
      const su = Math.hypot(sigma, cu / 2);
      const sv = Math.hypot(sigma, cv / 2);
      const peak = (step * GaussianIntegral * volume) / (2 * Math.PI * su * sv);
      const x = (positionGroup[i * 4 + u] - min[u]) / cu;
      const y = (positionGroup[i * 4 + v] - min[v]) / cv;
      const x1 = Math.min(GridSize - 1, Math.floor(x + (2 * su) / cu));
      const y1 = Math.min(GridSize - 1, Math.floor(y + (2 * sv) / cv));
      const grid = grids[k];
      for (let yi = Math.max(0, Math.floor(y - (2 * sv) / cv)); yi <= y1; ++yi) {
        for (let xi = Math.max(0, Math.floor(x - (2 * su) / cu)); xi <= x1; ++xi) {
          const dx = ((xi + 0.5 - x) * cu) / su;
          const dy = ((yi + 0.5 - y) * cv) / sv;
          const light = peak * Math.exp(-0.5 * (dx * dx + dy * dy));
          const o = (yi * GridSize + xi) * MaxLightChannels;
          for (let c = 0; c < MaxLightChannels; ++c) grid[o + c] += light * density[c];
        }
      }
    }
  }
  for (const grid of grids) {
    for (let o = 0; o < grid.length; ++o) {
      const c = o % MaxLightChannels;
      if (grid[o] > out[c]) out[c] = grid[o];
    }
  }
  for (let c = 0; c < MaxLightChannels; ++c) if (!(out[c] > 0) || !Number.isFinite(out[c])) out[c] = 1;
  return out;
}

/** The versions a scale was made of: the host's, the centers, the shapes, the amplitudes */
const ScaleStates = new WeakMap<object, number[]>();
const tmpScale = Vec4();

/**
 * The scale of the light of `values` (`uSplatLightScale`, its inverse: the sums are in it) made again where its data
 * changed: the geometry's own (`splatLightScale`), else estimated; true where the values changed
 */
export function updateSplatLight(values: GaussianSplatsValues): boolean {
  const { splatLightScale, splatCenters, tSplat, tSplatDensity, dSplatDensity, dSplatEncoding } = values;
  const { uSplatLightScale, uVertexCount } = values;
  const versions = [splatLightScale, splatCenters, tSplat, tSplatDensity, dSplatDensity].map((c) => c.ref.version);
  const last = ScaleStates.get(uSplatLightScale);
  if (last && versions.every((v, i) => v === last[i])) return false;
  ScaleStates.set(uSplatLightScale, versions);
  const given = splatLightScale.ref.value as Vec4 | undefined;
  if (given) {
    Vec4.copy(tmpScale, given);
  } else if (dSplatEncoding.ref.value === 'sog') {
    // no scales a splat on the CPU
    Vec4.set(tmpScale, 1, 1, 1, 1);
  } else {
    const shapes = tSplat.ref.value.array;
    const own = dSplatDensity.ref.value ? tSplatDensity.ref.value.array : undefined;
    estimateLightScale(tmpScale, splatCenters.ref.value.array, uVertexCount.ref.value, (i, density) => {
      if (own) Vec4.fromArray(density, own, i * SplatDensityStride);
      else Vec4.set(density, (shapes[i * 8 + 7] & 0xffff) / 65535, 0, 0, 0);
      // the logs of the scales in fixed point (`SplatLogScaleFactor`)
      return Math.exp((shapes[i * 8 + 4] + shapes[i * 8 + 5] + shapes[i * 8 + 6]) / 1024);
    });
  }
  const inverse = Vec4.create(1 / tmpScale[0], 1 / tmpScale[1], 1 / tmpScale[2], 1 / tmpScale[3]);
  if (Vec4.equals(inverse, uSplatLightScale.ref.value)) return false;
  ValueCell.update(uSplatLightScale, inverse);
  return true;
}
