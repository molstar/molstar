/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A volume's summaries in `plugin.models.volumes` (plugin › Volumes): a representation's type, level, color and eye,
// a map's voxel size. A chunk the feature's `init` loads, so the app's start carries none of it.

import { Vec3 } from '@molstar/core/math/linear-algebra';
import type { StateObjectCell } from '@molstar/core/state';
import { Grid } from '@molstar/model/model/volume/grid';
import type { VolumeLevelInfo, VolumeStats } from './model.js';

type ReprParamsLike = {
  type?: { name?: string; params?: { isoValue?: { kind: string; absoluteValue?: number; relativeValue?: number } } };
  colorTheme?: { name?: string; params?: { value?: number } };
};

/** A representation's summary from its params (plugin › Volumes). */
export function levelOf(cell: StateObjectCell, stats: VolumeStats): VolumeLevelInfo {
  const p = cell.transform.params as ReprParamsLike | undefined;
  const iso = p?.type?.params?.isoValue;
  const level =
    iso?.kind === 'relative'
      ? { value: stats.mean + (iso.relativeValue ?? 0) * stats.sigma, sigma: true }
      : iso?.kind === 'absolute'
        ? { value: iso.absoluteValue ?? 0, sigma: false }
        : undefined;
  const color = p?.colorTheme?.name === 'uniform' ? p.colorTheme.params?.value : undefined;
  return {
    ref: cell.transform.ref,
    type: p?.type?.name ?? '',
    ...(level ? { level } : {}),
    ...(typeof color === 'number' ? { color } : {}),
    visible: !cell.state.isHidden,
  };
}

/** A voxel's edge in Å: the grid's first axis in Cartesian space. */
export function voxelSizeOf(grid: Grid): number {
  const m = Grid.getGridToCartesianTransform(grid);
  const a = Vec3.transformMat4(Vec3(), Vec3.create(1, 0, 0), m);
  const o = Vec3.transformMat4(Vec3(), Vec3.create(0, 0, 0), m);
  return Vec3.distance(a, o);
}
