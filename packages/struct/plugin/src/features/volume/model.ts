/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `plugin.models.volumes` (plugin › Volumes): each map node with its statistics, its histogram and its
// representations, over the engine's cells. Read again only when an update touches a volume's cells; a map's histogram
// is computed once per map object (one pass over its values) and kept with it. A representation's summary (its type,
// level, color, eye) is what a row shows without reading the node.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import { calculateHistogram } from '@molstar/core/math/histogram';
import type { Grid } from '@molstar/model/model/volume/grid';
import type { StateObjectCell } from '@molstar/core/state';
import type { PluginContext } from '@molstar/engine/context';
import type { EngineDataChange } from '../../engine/bridge.js';
import { EngineObjectTypes, EngineTransformers, isVolumeNodeCell } from '../../models/scene-kinds.js';
import type { Ref } from '../../models/scene-types.js';
import { streamedFor } from './streamed.js';
import { redactText } from '../../security/text.js';

export interface VolumeStats {
  readonly min: number;
  readonly max: number;
  readonly mean: number;
  readonly sigma: number;
}

/** A volume representation as its row shows it: its type, level and color, and its eye. */
export interface VolumeLevelInfo {
  readonly ref: Ref;
  /** The engine's type name (`isosurface`, `direct-volume`, `slice`, `dot`, `segment`). */
  readonly type: string;
  /** Its iso level in the map's own units, and whether it was set in σ; none for a type without one. */
  readonly level?: { readonly value: number; readonly sigma: boolean };
  /** Its uniform color (`0xRRGGBB`); none for a theme that colors by value. */
  readonly color?: number;
  readonly visible: boolean;
}

/** A row of `plugin.models.volumes`. */
export interface VolumeInfo {
  readonly ref: Ref;
  readonly label: string;
  readonly stats: VolumeStats;
  /** Counts in `config.volume.histogramBins` bins from `stats.min` to `stats.max`. */
  readonly histogram: readonly number[];
  /** Its representations' refs, in the tree's order. */
  readonly representations: readonly Ref[];
  /** The grid's samples along each axis. */
  readonly grid: readonly [number, number, number];
  /** A voxel's edge in Å (the grid's first axis). */
  readonly voxelSize: number;
  /** Its representations' summaries, in `representations`' order. */
  readonly levels: readonly VolumeLevelInfo[];
}

/** What the engine's volume object holds that the model reads. */
interface GridLike {
  readonly grid: Grid & { readonly stats: VolumeStats };
}

/** What a row's summary is read with: a chunk the feature's `init` loads (none of it in the app's start). */
export type VolumeSummaries = typeof import('./summaries.js');

export class VolumesModel {
  readonly #state = new State<readonly VolumeInfo[]>([]);
  /** A map's voxel size, by the map's object: computed once. */
  readonly #voxels = new WeakMap<object, number>();
  /** The summaries' code, from `init` (before it, no volume exists). */
  summaries: VolumeSummaries | undefined;
  /** A map's histogram, by the map's object: computed once. */
  readonly #histograms = new WeakMap<object, readonly number[]>();

  constructor(
    private readonly engine: PluginContext,
    private readonly bins: number,
  ) {}

  get state(): ReadonlyState<readonly VolumeInfo[]> {
    return this.#state.asReadonly;
  }

  /** An engine update: read again when it touched a volume, a volume representation or a row listed now. */
  update(change: EngineDataChange) {
    const cells = this.engine.state.data.cells;
    const listed = this.#state.value;
    const touches = (ref: Ref) => {
      if (listed.some((v) => v.ref === ref || v.representations.includes(ref))) return true;
      const cell = cells.get(ref);
      return !!cell && isVolumeCell(cell);
    };
    if (change.changed.some(touches) || change.removed.some(touches)) this.#state.set(this.read());
  }

  /** The rows now, from the engine's tree in its order. */
  read(): VolumeInfo[] {
    const state = this.engine.state.data;
    const out: VolumeInfo[] = [];
    for (const [ref, cell] of state.cells) {
      if (!isVolumeNodeCell(cell)) continue;
      const volume = cell.obj?.data as GridLike | undefined;
      if (!volume?.grid) continue;
      const representations: Ref[] = [];
      collectRepresentations(state.tree.children, ref, cells(state), representations);
      const stats = { ...volume.grid.stats };
      const sum = this.summaries;
      const levels = sum ? representations.map((r) => sum.levelOf(state.cells.get(r)!, stats)) : [];
      let voxelSize = this.#voxels.get(volume);
      if (voxelSize === undefined && sum) this.#voxels.set(volume, (voxelSize = sum.voxelSizeOf(volume.grid)));
      const [nx, ny, nz] = volume.grid.cells.space.dimensions as unknown as number[];
      out.push({
        ref,
        label: redactText(cell.obj?.label ?? ref),
        stats,
        histogram: this.histogramOf(volume),
        representations,
        grid: [nx, ny, nz],
        voxelSize: voxelSize ?? 0,
        levels,
      });
    }
    return out;
  }

  histogramOf(volume: GridLike): readonly number[] {
    let h = this.#histograms.get(volume);
    if (!h) {
      const { min, max } = volume.grid.stats;
      h = Array.from(calculateHistogram(volume.grid.cells.data, this.bins, { min, max }).counts);
      this.#histograms.set(volume, h);
    }
    return h;
  }

  dispose() {
    this.#state.set([]);
  }
}

const cells = (state: PluginContext['state']['data']) => state.cells;

function isVolumeCell(cell: StateObjectCell): boolean {
  const type = cell.obj?.type.name;
  return (
    type === EngineObjectTypes.volume ||
    type === EngineObjectTypes.volumeRepresentation ||
    cell.transform.transformer.id === EngineTransformers.volumeRepresentation
  );
}

/** The volume representations under `ref`, through its decorators (a transform, a color volume). */
function collectRepresentations(
  children: { get(ref: Ref): { forEach(fn: (r: Ref) => void): void } | undefined },
  ref: Ref,
  all: ReadonlyMap<Ref, StateObjectCell>,
  out: Ref[],
) {
  children.get(ref)?.forEach((child) => {
    const cell = all.get(child);
    if (!cell) return;
    if (cell.transform.transformer.id === EngineTransformers.volumeRepresentation) out.push(child);
    else if (cell.transform.transformer.definition.isDecorator) collectRepresentations(children, child, all, out);
  });
}

/**
 * `plugin.models.densityRegions` (plugin › Volumes › Streaming): by structure, the regions its density stream has read.
 * A region arrives as a new data object on the stream's behavior (its query for another box or detail); a level, color
 * or eye edit updates the behavior cell with the same data (the engine's query cache), so it is no region. Why a count:
 * the streamed data are no node's (the cells keep their objects), so nothing else moves.
 */
export class DensityRegionsModel {
  readonly #state = new State<ReadonlyMap<Ref, number>>(new Map());
  /** Each stream's behavior cell: its structure and the data it held last. */
  readonly #streams = new Map<Ref, { readonly structure: Ref; data: unknown }>();
  /** Each behavior's failures listened to, by its cell. */
  readonly #failures = new Map<Ref, { readonly of: unknown; off(): void }>();
  /** Told when a stream's region could not be read. */
  onFailed: (() => void) | undefined;
  /** The streaming behavior's transformer id, from `init` (before it, nothing streams). */
  behavior: string | undefined;

  constructor(private readonly engine: PluginContext) {}

  get state(): ReadonlyState<ReadonlyMap<Ref, number>> {
    return this.#state.asReadonly;
  }

  update(change: EngineDataChange) {
    if (!this.behavior) return;
    const cells = this.engine.state.data.cells;
    let next: Map<Ref, number> | undefined;
    const write = () => (next ??= new Map(this.#state.value));
    // a stream gone: its structure's count with it
    for (const ref of change.removed) {
      const s = this.#streams.get(ref);
      this.#failures.get(ref)?.off();
      this.#failures.delete(ref);
      if (!s) continue;
      this.#streams.delete(ref);
      write().delete(s.structure);
    }
    for (const ref of change.changed) {
      const cell = cells.get(ref);
      if (cell?.transform.transformer.id !== this.behavior) continue;
      this.#listen(ref, cell?.obj?.data as Failing | undefined);
      const data = regionOf(cell.obj?.data);
      const known = this.#streams.get(ref);
      if (known && known.data === data) continue;
      const structure = known?.structure ?? streamedFor(this.engine, ref);
      if (!structure) continue;
      this.#streams.set(ref, { structure, data });
      if (data === undefined) continue;
      write().set(structure, (next!.get(structure) ?? 0) + 1);
    }
    if (next) this.#state.set(next);
  }

  #listen(ref: Ref, behavior: Failing | undefined) {
    const known = this.#failures.get(ref);
    if (known?.of === behavior) return;
    known?.off();
    this.#failures.delete(ref);
    const sub = behavior?.failures?.subscribe(() => this.onFailed?.());
    if (sub) this.#failures.set(ref, { of: behavior, off: () => sub.unsubscribe() });
  }

  dispose() {
    for (const f of this.#failures.values()) f.off();
    this.#failures.clear();
    this.#streams.clear();
    this.#state.set(new Map());
  }
}

/** What of a streaming behavior tells a region that failed. */
interface Failing {
  readonly failures?: { subscribe(f: () => void): { unsubscribe(): void } };
}

/** The region a behavior holds: its first channel's data object (every channel is read in one query). */
function regionOf(behavior: unknown): unknown {
  const channels = (behavior as { channels?: Record<string, { data?: unknown } | undefined> } | undefined)?.channels;
  if (!channels) return undefined;
  for (const c of Object.values(channels)) if (c?.data) return c.data;
  return undefined;
}
