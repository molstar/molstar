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
import type { ContextMenuItem } from '@molstar/ui/components/context-menu/context-menu';
import { type ValueUnit, valueText } from '@molstar/ui/components/histogram/histogram';
import type { Ref, SceneNode, StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { VolumeInfo, VolumeLevelInfo } from '@molstar/struct-plugin/default';
import { hexOf, VolumeTypeIcons, VolumeTypeWords } from './volume-words.js';

export interface VolumeRowsHost {
  readonly plugin: StructPlugin;
  run(id: string, args?: object, options?: { gesture?: string }): Promise<StructResult>;
}

/** What a volume's "…" adds (`volume.add-representation`'s types). */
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
    readonly unit: State<ValueUnit>,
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
      return v && l?.level ? valueText(unit, l.level.value, v.stats) : '';
    });
  }

  /** A representation's color mark: its uniform color; none for a theme by value. */
  reprColor(ref: Ref): ReadonlyState<string | undefined> {
    return derive(this.level(ref), (l) => (l?.color !== undefined ? hexOf(l.color) : undefined));
  }

  /** A volume's "…": Add representation › (its types), then the tree's own (Move…, Clip this…, Remove). */
  volumeMenu(ref: Ref): ContextMenuItem[] {
    if (this.host.plugin.commands.get('volume.add-representation') === undefined) return [];
    return [
      {
        id: 'add-representation',
        label: 'Add representation',
        icon: 'plus',
        run: () => {},
        items: Adds.map(([type, label]) => ({
          id: `type:${type}`,
          label,
          run: () => void this.host.run('volume.add-representation', { volume: ref, type }),
        })),
      },
    ];
  }

  reprMenu(ref: Ref): ContextMenuItem[] {
    return [
      { id: 'remove', label: 'Remove', icon: 'trash-2', run: () => void this.host.run('volume.remove', { ref }) },
    ];
  }
}
