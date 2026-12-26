/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The units of a map's level (plugin › Volumes): σ from the mean, or the map's own, and the engine's iso value in each.

import type { VolumeStats } from './model.js';

export type LevelUnit = 'sigma' | 'absolute';
/** The engine's iso value as a cell's params have it. */
export type Iso = { kind: 'relative'; relativeValue: number } | { kind: 'absolute'; absoluteValue: number };

/** A value in σ from the mean (σ 0: counted in units). */
export function sigmaOf(value: number, stats: VolumeStats): number {
  return (value - stats.mean) / (stats.sigma || 1);
}

/** A value from σ. */
export function fromSigma(sigmas: number, stats: VolumeStats): number {
  return stats.mean + sigmas * (stats.sigma || 1);
}

/**
 * A level as the engine's iso value in the unit shown: σ kept relative, map units absolute (v5's two kinds); `typed`,
 * the number as written in that unit, kept as is (a typed value reads back as typed).
 */
export function isoIn(unit: LevelUnit, value: number, stats: VolumeStats, typed?: number): Iso {
  if (unit === 'sigma') return { kind: 'relative', relativeValue: typed ?? Number(sigmaOf(value, stats).toFixed(3)) };
  return { kind: 'absolute', absoluteValue: typed ?? Number(value.toPrecision(6)) };
}

/** An iso value in the map's own units. */
export function absoluteOf(iso: Iso | undefined, stats: VolumeStats): number | undefined {
  if (!iso) return undefined;
  return iso.kind === 'relative' ? fromSigma(iso.relativeValue, stats) : iso.absoluteValue;
}
