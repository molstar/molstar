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
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { Grid } from '@molstar/model/model/volume/grid';
import type { StateObjectCell } from '@molstar/core/state';
import type { PluginContext } from '@molstar/plugin/context';
import type { EngineDataChange } from '../../engine/bridge.js';
import { EngineObjectTypes, EngineTransformers, isVolumeNodeCell } from '../../models/scene-kinds.js';
import type { Ref } from '../../models/scene-types.js';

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

type ReprParamsLike = {
  type?: { name?: string; params?: { isoValue?: { kind: string; absoluteValue?: number; relativeValue?: number } } };
  colorTheme?: { name?: string; params?: { value?: number } };
};

export class VolumesModel {
  readonly #state = new State<readonly VolumeInfo[]>([]);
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
      const levels = representations.map((r) => levelOf(state.cells.get(r)!, stats));
      const [nx, ny, nz] = volume.grid.cells.space.dimensions as unknown as number[];
      out.push({
        ref,
        label: cell.obj?.label ?? ref,
        stats,
        histogram: this.histogramOf(volume),
        representations,
        grid: [nx, ny, nz],
        voxelSize: voxelSizeOf(volume.grid),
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

/** A representation's summary from its params (plugin › Volumes). */
function levelOf(cell: StateObjectCell, stats: VolumeStats): VolumeLevelInfo {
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
function voxelSizeOf(grid: Grid): number {
  const m = Grid.getGridToCartesianTransform(grid);
  const a = Vec3.transformMat4(Vec3(), Vec3.create(1, 0, 0), m);
  const o = Vec3.transformMat4(Vec3(), Vec3.create(0, 0, 0), m);
  return Vec3.distance(a, o);
}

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
