/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { DefaultMeshLodLevels } from '@molstar/graphics/geo/geometry/mesh/mesh-levels';
import type { ParticleTarget } from '@molstar/model/model/particles/particle-list';
import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';
import { adjustBlobSurfaceResolution } from '../../../structure/visual/util/blob-surface.js';
import { SurfaceLevelError } from '../../../structure/visual/util/surface-levels.js';
import { BlobSurfaceTargetLevelGrids } from './blob-surface.js';
import { type CartoonTargetProps, getCartoonMeshStarts } from './cartoon.js';
import type { ParticleTargetProps } from './common.js';
import { GaussianSurfaceTargetLevelGrids } from './gaussian-surface.js';
import { TargetFarOnly, TargetNearLevel } from './geometry.js';
import { MolecularSurfaceTargetLevelGrids } from './molecular-surface.js';
import { getVolumeTargetStarts, TargetVolumeLevel, VolumeTargetSlots, type VolumeTargetProps } from './volume.js';

// The levels of a far-only target (`representation-far.ts`): what each of its objects is made of, and where a view
// wants which

/** how far before its far level's start a far-only target's surface is made: times that start */
export const FarMakeAhead = 2;
/** as `FarMakeAhead`, of a cartoon's mesh: less, what stands in till it is made a cartoon too */
const CartoonMakeAhead = 1.25;

const farProps = new WeakMap<ParticleTargetProps, ParticleTargetProps>();
/** a far-only target's far object alone */
export function getFarProps(props: ParticleTargetProps) {
  let p = farProps.get(props);
  if (!p) farProps.set(props, (p = { ...props, [TargetFarOnly]: true } as ParticleTargetProps));
  return p;
}
export const isCartoon = (props: ParticleTargetProps) => (props as { type?: string }).type === 'cartoon';
/**
 * A far-only target's surface from its level `level` on (0 its finest, `j` its grid `j - 1`'s: `getNearGrids`), the
 * finer ones not made; of a `volume` its isosurface from that of its grids on
 */
const nearPropsByLevel = new WeakMap<ParticleTargetProps, ParticleTargetProps[]>();
export function getNearProps(props: ParticleTargetProps, level: number, volume = false) {
  let byLevel = nearPropsByLevel.get(props);
  if (!byLevel) nearPropsByLevel.set(props, (byLevel = []));
  let p = byLevel[level];
  if (!p) {
    const grid = level > 0 && !volume && !isCartoon(props) ? getNearGrids(props)[level - 1] : undefined;
    const from: object = volume ? { [TargetVolumeLevel]: level } : isCartoon(props) ? { [TargetNearLevel]: level } : {};
    p = {
      ...props,
      [TargetFarOnly]: 'near',
      ...from,
      ...(grid !== undefined ? { resolution: grid, adjustResolution: false } : {}),
    } as ParticleTargetProps;
    byLevel[level] = p;
  }
  return p;
}
/** a far-only target's grids coarser than its finest (`setTargetSurfaceLevels`: of at least twice its spacing) */
function getNearGrids(props: ParticleTargetProps) {
  const p = props as unknown as {
    type: string;
    resolution: number;
    adjustResolution?: boolean;
    blobSize: number;
    blobMethod: never;
    blobShape: never;
  };
  const grids =
    p.type === 'blob-surface'
      ? BlobSurfaceTargetLevelGrids
      : p.type === 'molecular-surface'
        ? MolecularSurfaceTargetLevelGrids
        : GaussianSurfaceTargetLevelGrids;
  const finest =
    p.type === 'blob-surface' && p.adjustResolution ? adjustBlobSurfaceResolution(p.resolution, p) : p.resolution;
  return grids.filter((g) => g >= 2 * finest).slice(0, DefaultMeshLodLevels - 2);
}
/** where the levels of a far-only target between its finest and its far one start (Å a pixel covers) */
function getNearStarts(props: ParticleTargetProps, target: ParticleTarget) {
  if (target.kind === 'volume') return getVolumeTargetStarts(target.volume, props as VolumeTargetProps).slice(1);
  if (isCartoon(props)) return getCartoonMeshStarts(props as unknown as CartoonTargetProps).slice(1, -1);
  const tolerance = (props as { lodTolerance?: number }).lodTolerance ?? 0;
  return tolerance > 0 ? getNearGrids(props).map((g) => (SurfaceLevelError * g) / tolerance) : [];
}
/** How many levels a list's far-only targets are told by: a volume's more than the others' */
export function getWantedLevelCount(targets: Iterable<{ readonly target: ParticleTarget }>) {
  for (const { target } of targets) if (target.kind === 'volume') return VolumeTargetSlots + 1;
  return DefaultMeshLodLevels;
}

/**
 * A far-only target's levels it is told by, each `FarMakeAhead` times its own start: its finest, its grids' starting
 * before its far level (`getNearStarts`), its far level (the last), `count` in all (`getWantedLevelCount`). The level a
 * view draws a copy at the one made. `own`: its far object's
 */
export function createWantedLevels(
  own: LodLevelsValue,
  props: ParticleTargetProps,
  target: ParticleTarget,
  count = DefaultMeshLodLevels,
) {
  const far = own[1][0];
  const starts = [0];
  for (const start of getNearStarts(props, target)) if (start < far && starts.length < count - 1) starts.push(start);
  // as many levels for every target (a merged object's members' own ranges of one count): none before the far one
  while (starts.length < count - 1) starts.push(far);
  starts.push(far);
  const ahead = isCartoon(props) ? CartoonMakeAhead : FarMakeAhead;
  const value = starts.map((start, j) => [
    start * ahead,
    j + 1 < starts.length ? starts[j + 1] * ahead : Infinity,
    0,
    1,
    1,
    0,
  ]) as unknown as LodLevelsValue[0][];
  return Object.assign(value, { pixelSize: own.pixelSize, ranges: true, fade: 0 }) as LodLevelsValue;
}
