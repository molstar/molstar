/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The particle rows' words (viewer › Particles), what Scene names before the rows' module loads: a representation
// type's words and icon, the types a list can have (the menu's Add representation and the inspector's strip share
// them), the common color themes, a frame row's key.

import type { Ref } from '@molstar/struct-plugin';
import type { ParticleListInfo } from '@molstar/struct-plugin/default';

/** The particle representation types in people's words, in their order. */
export const ParticleTypeWords: Readonly<Record<string, string>> = {
  spacefill: 'Spacefill',
  orientation: 'Orientation',
  fibers: 'Fibers',
  target: 'Target',
};

/** No particles icon in the set: a list's dots, an orientation's axes, a fiber's line, a target's structure. */
export const ParticleTypeIcons: Readonly<Record<string, string>> = {
  spacefill: 'spacefill',
  orientation: 'axis-3d',
  fibers: 'line-squiggle',
  target: 'structure',
};
export const ParticleListIcon = 'grip-vertical';
export const ParticleCellIcon = 'periodic-box';

/** The swatches' color themes for a particle representation (`viewerSpec.inspector.particles.commonThemes`). */
export const ParticleThemes: readonly string[] = [
  'particle-index',
  'particle-entity',
  'particle-compartment',
  'particle-hierarchy',
  'uniform',
];

/** A type a list can have, or why not (EC-375): Orientation is not listed for a list without orientations. */
export interface ParticleTypeChoice {
  readonly value: string;
  readonly label: string;
  readonly icon: string;
  readonly disabled?: string;
}

/**
 * The types a list can be drawn as: Orientation only with orientations, Fibers and Target greyed with why (Target until
 * a target stands for its particles).
 */
export function particleTypes(list: ParticleListInfo | undefined): ParticleTypeChoice[] {
  const out: ParticleTypeChoice[] = [];
  for (const [value, label] of Object.entries(ParticleTypeWords)) {
    if (value === 'orientation' && !list?.orientations) continue;
    const disabled =
      value === 'fibers' && !list?.fibers
        ? 'No fibers in this list'
        : value === 'target' && !list?.targets.length
          ? 'No targets in this list'
          : value === 'target' && !list?.targets.some((t) => t.state === 'ok')
            ? 'Set its target first'
            : undefined;
    out.push({ value, label, icon: ParticleTypeIcons[value], ...(disabled ? { disabled } : {}) });
  }
  return out;
}

/** The picked key of a list's frame row (it has no node of its own): its list's id under it. */
export const particleFramesKey = (list: Ref) => `${list}/frames`;

const count = (n: number) => n.toLocaleString('en-US');
const plural = (n: number, one: string) => `${count(n)} ${n === 1 ? one : `${one}s`}`;

/** A list's facts on its row: "12,480 particles · 1 target" (a list read by tiles: what the shown frame draws). */
export function listFactsText(list: ParticleListInfo | undefined): string {
  if (!list) return '';
  const parts = [list.tiled ? `${count(list.count)} drawn` : plural(list.count, 'particle')];
  if (list.targets.length) parts.push(plural(list.targets.length, 'target'));
  return parts.join(' · ');
}

/** Why a list or its Target representation carries the warning mark: its failed targets (EC-373). */
export function failedText(list: ParticleListInfo | undefined): string | undefined {
  const failed = list?.targets.filter((t) => t.state === 'failed') ?? [];
  if (!failed.length) return undefined;
  return failed.length === 1
    ? (failed[0].error?.message ?? `'${failed[0].name}' failed`)
    : `${failed.length} targets failed`;
}
