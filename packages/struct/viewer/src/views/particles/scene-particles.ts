/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What Scene's tree asks of its particle rows (viewer › Particles › Rows): the rows' chunk loaded at the first list
// (the app's start carries none of it), which lists have frames (the frame row's), and the tree's questions of a row
// answered by the chunk (undefined: not a particle row, or not loaded yet; the rows are drawn again when it arrives).

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { LoadOnce } from '@molstar/ui/load-once';
import type { TxField } from '@molstar/ui/commands/transactions';
import type { Ref, SceneNode, StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { ParticleListInfo } from '@molstar/struct-plugin/default';
import type { SceneCode } from '../scene/scene-code.js';
import type { SceneRow } from '../scene/scene-tree.js';
import type { ParticleRows } from './particle-rows.js';
import type { EditRunOptions } from '../run-options.js';

export interface SceneParticlesHost {
  readonly plugin: StructPlugin;
  run(id: string, args?: object, options?: EditRunOptions): Promise<StructResult>;
}

const Kinds = new Set(['particles', 'particles-representation', 'particles-cell']);

/** The particles model, when the feature is composed. */
export const particlesOf = (plugin: StructPlugin) =>
  (plugin.models as { particles?: ReadonlyState<readonly ParticleListInfo[]> }).particles;

/** The list whose frames play, if any (the canvas's chip and bar follow it, viewer › Particles › Frames). */
export function playingList(plugin: StructPlugin): ReadonlyState<Ref | undefined> | undefined {
  const lists = particlesOf(plugin);
  return lists ? derive(lists, (ls) => ls.find((l) => l.frames?.playing)?.ref) : undefined;
}

/** Loaded once for Scene and for the canvas's menu. */
export const ParticleRowsCode = new LoadOnce(() => import('./particle-rows.js'));

export class SceneParticles {
  /** The rows (at the first list). */
  rows: ParticleRows | undefined;
  /** The chunk's load (tests await it). */
  loaded: Promise<void> = Promise.resolve();
  readonly #framed = new Map<Ref, ReadonlyState<boolean>>();
  #asked = false;
  #disposed = false;

  constructor(
    private readonly host: SceneParticlesHost,
    private readonly code: SceneCode,
    /** The chunk arrived: every row drawn anew. */
    private readonly arrived: () => void,
  ) {}

  /** The chunk the scene's roots need, loaded once. */
  need(roots: readonly SceneNode[]) {
    if (this.#asked || !particlesOf(this.host.plugin) || !roots.some((n) => n.kind === 'particles')) return;
    this.#asked = true;
    this.loaded = this.code.need(ParticleRowsCode, 'The particles’ rows', (m) => {
      if (this.#disposed) return;
      this.rows = new m.ParticleRows(this.host);
      this.arrived();
    });
  }

  /** Whether a list has frames (its frame row first under it); `watch` is told the state the answer follows. */
  hasFrames(list: Ref, watch: (state: ReadonlyState<boolean>) => void): boolean {
    const lists = particlesOf(this.host.plugin);
    if (!lists) return false;
    let framed = this.#framed.get(list);
    if (!framed) {
      framed = derive(lists, (ls) => (ls.find((l) => l.ref === list)?.frames?.count ?? 0) > 1);
      this.#framed.set(list, framed);
    }
    watch(framed);
    return framed.value;
  }

  /** Only these lists are kept: the rest let go (a list gone). */
  keep(roots: readonly SceneNode[]) {
    const keep = new Set(roots.map((n) => n.id));
    for (const ref of this.#framed.keys()) if (!keep.has(ref)) this.#framed.delete(ref);
  }

  #mine(row: SceneRow) {
    return row.type === 'node' && Kinds.has(row.kind ?? '') ? this.rows : undefined;
  }

  label(row: SceneRow): ReadonlyState<string> | undefined {
    return this.#mine(row)?.label(row.id!, row.kind!);
  }

  facts(row: SceneRow): ReadonlyState<string> | undefined {
    return this.#mine(row)?.facts(row.id!, row.kind!);
  }

  color(row: SceneRow): ReadonlyState<string | undefined> | undefined {
    return this.#mine(row)?.color(row.id!, row.kind!);
  }

  colorField(row: SceneRow): TxField<number> | undefined {
    return row.kind === 'particles-representation' ? this.#mine(row)?.colorField(row.id!) : undefined;
  }

  icon(row: SceneRow): ReadonlyState<string> | undefined {
    return this.#mine(row)?.icon(row.id!, row.kind!);
  }

  /** The warning mark's why (a failed target, EC-373) on a list's row and its Target representation's. */
  warning(row: SceneRow): ReadonlyState<string | undefined> | undefined {
    return this.#mine(row)?.warning(row.id!, row.kind!);
  }

  dispose() {
    this.#disposed = true;
  }
}
