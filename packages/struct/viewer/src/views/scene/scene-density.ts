/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What Scene's tree asks of its volume rows (viewer › Volume › Rows): the volume rows' chunk loaded at the first
// volume, the Density rows' at the first structure (the app's start carries neither), and the tree's questions of a
// row answered by them (undefined: not theirs, or not loaded yet; the rows are drawn again when a chunk arrives).

import { type ReadonlyState, State } from '@molstar/core/reactive';
import type { TxField, TxSpec } from '@molstar/ui/commands/transactions';
import { LoadOnce } from '@molstar/ui/load-once';
import type { LevelUnit } from '../../parts/iso-level/units.js';
import type { SceneNode, StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { DensityRows } from '../volume/density-rows.js';
import type { VolumeRows } from '../volume/volume-rows.js';
import type { SceneCode } from './scene-code.js';
import type { SceneRow } from './scene-tree.js';
import type { EditRunOptions } from '../run-options.js';

export interface SceneVolumesHost {
  readonly plugin: StructPlugin;
  run(id: string, args?: object, options?: EditRunOptions): Promise<StructResult>;
}

/** Loaded once for Scene and for the canvas's menu. */
export const VolumeRowsCode = new LoadOnce(() => import('../volume/volume-rows.js'));
const DensityRowsCode = new LoadOnce(() => import('../volume/density-rows.js'));

export class SceneVolumes {
  /** σ or map units: the rows', the histograms' and the fields' one switch. */
  readonly unit = new State<LevelUnit>('sigma');
  /** The volume rows (at the first volume) and the Density rows (at the first structure, with streaming). */
  rows: VolumeRows | undefined;
  density: DensityRows | undefined;
  /** The chunks' loads (tests await it). */
  loaded: Promise<void> = Promise.resolve();
  #rowsAsked = false;
  #densityAsked = false;
  #disposed = false;

  constructor(
    private readonly host: SceneVolumesHost,
    private readonly code: SceneCode,
    /** A chunk arrived: every row drawn anew. */
    private readonly arrived: () => void,
  ) {}

  /** The chunks the scene's roots need, loaded once each. */
  need(roots: readonly SceneNode[]) {
    if (!('volumes' in this.host.plugin.models)) return;
    if (!this.#rowsAsked && roots.some((n) => n.kind === 'volume')) {
      this.#rowsAsked = true;
      this.#load(VolumeRowsCode, 'The volumes’ rows', (m) => {
        this.rows = new m.VolumeRows(this.host, this.unit);
      });
    }
    const streams = this.host.plugin.commands.get('volume.get-streaming') !== undefined;
    if (!this.#densityAsked && streams && roots.some((n) => n.kind === 'structure')) {
      this.#densityAsked = true;
      this.#load(DensityRowsCode, 'The density’s rows', (m) => {
        this.density = new m.DensityRows(this.host, this.unit);
      });
    }
  }

  #load<T>(code: LoadOnce<T>, what: string, make: (code: T) => void) {
    const done = this.code.need(code, what, (m) => {
      if (this.#disposed) return;
      make(m);
      this.arrived();
    });
    this.loaded = Promise.all([this.loaded, done]).then(() => {});
  }

  #structureOf(row: SceneRow) {
    return this.host.plugin.models.scene.structureOf(row.id!);
  }

  label(row: SceneRow, node: ReadonlyState<SceneNode | undefined>): ReadonlyState<string> | undefined {
    return row.kind === 'volume-representation' ? this.rows?.label(row.id!, node) : undefined;
  }

  facts(row: SceneRow): ReadonlyState<string> | undefined {
    if (row.type === 'density') return this.density?.facts(row.structure!);
    if (row.kind === 'volume') return this.rows?.volumeFacts(row.id!);
    if (row.kind === 'volume-representation') return this.rows?.reprFacts(row.id!);
    if (row.kind === 'density-channel') return this.density?.channelFacts(this.#structureOf(row), row.id!);
    return undefined;
  }

  color(row: SceneRow): ReadonlyState<string | undefined> | undefined {
    if (row.kind === 'volume-representation') return this.rows?.reprColor(row.id!);
    if (row.kind === 'density-channel') return this.density?.channelColor(this.#structureOf(row), row.id!);
    return undefined;
  }

  colorField(row: SceneRow): TxField<number> | undefined {
    if (row.kind === 'volume-representation') return this.rows?.colorField(row.id!);
    if (row.kind === 'density-channel') return this.density?.colorField(this.#structureOf(row), row.id!);
    return undefined;
  }

  icon(row: SceneRow): ReadonlyState<string> | undefined {
    if (row.type === 'density') return new State('cloud');
    return row.kind === 'volume-representation' ? this.rows?.icon(row.id!) : undefined;
  }

  /** A Density's eye or a channel's (the stream's) as the key it edits; false for another row. */
  eyeSpec(row: SceneRow): TxSpec<boolean> | undefined | false {
    if (row.type === 'density') return this.density?.eyeSpec(row.structure!);
    if (row.kind === 'density-channel') return this.density?.channelEyeSpec(this.#structureOf(row), row.id!);
    return false;
  }

  dispose() {
    this.#disposed = true;
    this.density?.dispose();
  }
}
