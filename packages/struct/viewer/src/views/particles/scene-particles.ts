/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What Scene's tree asks of its particle rows (viewer › Particles › Rows): the rows' chunk loaded at the first list
// (the app's start carries none of it), which lists have frames (the frame row's), and the tree's questions of a row
// answered by the chunk (undefined: not a particle row, or not loaded yet; the rows are drawn again when it arrives).

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import type { ContextMenuItem } from '@molstar/ui/components/context-menu/context-menu';
import type { Ref, SceneNode, StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { ParticleListInfo } from '@molstar/struct-plugin/default';
import type { SceneRow } from '../scene/scene-tree.js';
import type { ParticleRows } from './particle-rows.js';

export interface SceneParticlesHost {
  readonly plugin: StructPlugin;
  run(id: string, args?: object, options?: { gesture?: string }): Promise<StructResult>;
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
    /** The chunk arrived: every row drawn anew. */
    private readonly arrived: () => void,
  ) {}

  /** The chunk the scene's roots need, loaded once. */
  need(roots: readonly SceneNode[]) {
    if (this.#asked || !particlesOf(this.host.plugin) || !roots.some((n) => n.kind === 'particles')) return;
    this.#asked = true;
    this.loaded = import('./particle-rows.js').then((m) => {
      this.rows = new m.ParticleRows(this.host);
      if (!this.#disposed) this.arrived();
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

  icon(row: SceneRow): ReadonlyState<string> | undefined {
    return this.#mine(row)?.icon(row.id!, row.kind!);
  }

  /** The warning mark's why (a failed target, EC-373) on a list's row and its Target representation's. */
  warning(row: SceneRow): ReadonlyState<string | undefined> | undefined {
    return this.#mine(row)?.warning(row.id!, row.kind!);
  }

  /** A list's "…" (Add representation ›, Focus) or a representation's; Move and Remove are the tree's. */
  menu(row: SceneRow): ContextMenuItem[] {
    return this.#mine(row)?.menu(row.id!, row.kind!) ?? [];
  }

  dispose() {
    this.#disposed = true;
  }
}
