/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene's volume rows (viewer › Volume › Rows), headless, a chunk Scene loads at the first volume: what a volume's and
// a volume representation's row shows (its words, level in the shared unit, color mark) and their "…" items, each
// action a command run as the person's. A structure's Density is `density-rows.ts`'s; the inspectors are another
// chunk's (`volume-inspector.ts`).

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { MenuItem } from '@molstar/ui/components/context-menu/context-menu';
import { type LevelUnit, levelText } from '../../parts/iso-level/units.js';
import type { Ref, SceneNode, StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { VolumeInfo, VolumeLevelInfo } from '@molstar/struct-plugin/default';
import type { TxField } from '@molstar/ui/commands/transactions';
import { uniformField } from '../edit-through.js';
import { hexOf, VolumeTypeIcons, VolumeTypeWords } from './volume-words.js';
import type { EditRunOptions } from '../run-options.js';

export interface VolumeRowsHost {
  readonly plugin: StructPlugin;
  run(id: string, args?: object, options?: EditRunOptions): Promise<StructResult>;
}

/** What a volume's Add representation offers (`volume.add-representation`'s types). */
const Adds: readonly [string, string][] = [
  ['isosurface', 'Isosurface'],
  ['direct-volume', 'Direct volume'],
  ['slice', 'Slice'],
  ['dots', 'Dots'],
];

export class VolumeRows {
  constructor(
    private readonly host: VolumeRowsHost,
    /** σ or map units: the rows' levels and the inspectors' share it (one switch). */
    readonly unit: State<LevelUnit>,
  ) {}

  /** A volume representation is named by its type (it has no name of its own). */
  label(ref: Ref, node: ReadonlyState<SceneNode | undefined>): ReadonlyState<string> {
    return derive([this.reprLabel(ref), node], (t, n) => t ?? n?.label ?? '');
  }

  icon(ref: Ref): ReadonlyState<string> {
    return derive(this.level(ref), (l) => VolumeTypeIcons[l?.type ?? ''] ?? 'volume');
  }

  // --- a volume and its representations ---

  info(ref: Ref): ReadonlyState<VolumeInfo | undefined> {
    const volumes = this.host.plugin.models.volumes;
    return volumes
      ? derive(volumes, (vs) => vs.find((v) => v.ref === ref || v.representations.includes(ref)))
      : new State(undefined);
  }

  level(ref: Ref): ReadonlyState<VolumeLevelInfo | undefined> {
    return derive(this.info(ref), (v) => v?.levels.find((l) => l.ref === ref));
  }

  /** A volume's facts: its grid and voxel size ("80 × 100 × 144 · 0.96 Å"). */
  volumeFacts(ref: Ref): ReadonlyState<string> {
    return derive(this.info(ref), (v) => (v ? `${v.grid.join(' × ')} · ${Number(v.voxelSize.toPrecision(3))} Å` : ''));
  }

  /** A representation's label: its type in words. */
  reprLabel(ref: Ref): ReadonlyState<string | undefined> {
    return derive(this.level(ref), (l) => (l ? (VolumeTypeWords[l.type] ?? l.type) : undefined));
  }

  /** A representation's facts: its level in the shared unit ("1.50 σ"). */
  reprFacts(ref: Ref): ReadonlyState<string> {
    return derive([this.info(ref), this.unit], (v, unit) => {
      const l = v?.levels.find((x) => x.ref === ref);
      return v && l?.level ? levelText(unit, l.level.value, v.stats) : '';
    });
  }

  /** A representation's color mark: its uniform color; none for a theme by value. */
  reprColor(ref: Ref): ReadonlyState<string | undefined> {
    return derive(this.level(ref), (l) => (l?.color !== undefined ? hexOf(l.color) : undefined));
  }

  /** A uniform color as a control sets it where it stands (one value with the inspector's: the cell's own key). */
  colorField(ref: Ref): TxField<number> {
    return uniformField(this.host, ref, 'volume.set-representation');
  }

  /** What Add representation › offers a volume. */
  adds(ref: Ref): MenuItem[] {
    return Adds.map(([type, label]) => ({
      id: `type:${type}`,
      label,
      run: () => void this.host.run('volume.add-representation', { volume: ref, type }),
    }));
  }
}
