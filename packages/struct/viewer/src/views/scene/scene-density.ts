/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What Scene's tree asks of its volume rows (viewer › Volume › Rows): the volume rows' chunk loaded at the first
// volume, the Density rows' at the first structure (the app's start carries neither), and the tree's questions of a
// row answered by them (undefined: not theirs, or not loaded yet; the rows are drawn again when a chunk arrives).

import { type ReadonlyState, State } from '@molstar/core/reactive';
import type { ContextMenuItem } from '@molstar/ui/components/context-menu/context-menu';
import type { ValueUnit } from '@molstar/ui/components/histogram/histogram';
import type { SceneNode, StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { DensityRows } from '../volume/density-rows.js';
import type { VolumeRows } from '../volume/volume-rows.js';
import type { SceneRow } from './scene-tree.js';

export interface SceneVolumesHost {
  readonly plugin: StructPlugin;
  run(id: string, args?: object, options?: { gesture?: string }): Promise<StructResult>;
}

export class SceneVolumes {
  /** σ or map units: the rows', the histograms' and the fields' one switch. */
  readonly unit = new State<ValueUnit>('sigma');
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
    /** A chunk arrived: every row drawn anew. */
    private readonly arrived: () => void,
  ) {}

  /** The chunks the scene's roots need, loaded once each. */
  need(roots: readonly SceneNode[]) {
    if (!('volumes' in this.host.plugin.models)) return;
    if (!this.#rowsAsked && roots.some((n) => n.kind === 'volume')) {
      this.#rowsAsked = true;
      this.#load(import('../volume/volume-rows.js').then((m) => (this.rows = new m.VolumeRows(this.host, this.unit))));
    }
    const streams = this.host.plugin.commands.get('volume.get-streaming') !== undefined;
    if (!this.#densityAsked && streams && roots.some((n) => n.kind === 'structure')) {
      this.#densityAsked = true;
      this.#load(
        import('../volume/density-rows.js').then((m) => (this.density = new m.DensityRows(this.host, this.unit))),
      );
    }
  }

  #load(chunk: Promise<unknown>) {
    const done = chunk.then(() => void (this.#disposed || this.arrived()));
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

  icon(row: SceneRow): ReadonlyState<string> | undefined {
    if (row.type === 'density') return new State('cloud');
    return row.kind === 'volume-representation' ? this.rows?.icon(row.id!) : undefined;
  }

  /** A Density's eye or a channel's (the stream's): its run, to settle; false for another row. */
  toggle(row: SceneRow, shown: boolean): Promise<unknown> | undefined | false {
    if (row.type === 'density') return this.density?.toggle(row.structure!);
    if (row.kind === 'density-channel') return this.density?.toggleChannel(this.#structureOf(row), row.id!, shown);
    return false;
  }

  /** A Density's, a volume's (Add representation ›, before the tree's own) or a representation's "…". */
  menu(row: SceneRow): ContextMenuItem[] {
    if (row.type === 'density') return this.density?.menu(row.structure!) ?? [];
    if (row.kind === 'volume') return this.rows?.volumeMenu(row.id!) ?? [];
    if (row.kind === 'volume-representation') return this.rows?.reprMenu(row.id!) ?? [];
    return [];
  }

  dispose() {
    this.#disposed = true;
    this.density?.dispose();
  }
}
