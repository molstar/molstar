/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene's group rows that are picked as a node is (viewer › Sequence, Trajectory): the Sequence node's and the frame
// row's keys (`<structure>/<group>`), and which structures have a frame row (the plugin's frames model past one frame),
// followed per structure and let go when one goes.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import type { Ref, StructPlugin } from '@molstar/struct-plugin';
import type { SceneGroup } from '../scene/scene-tree.js';
import { trajectoryOf } from './frames.js';

/** The groups whose rows are picked as a node is (each has an inspector). */
const PickedGroups: readonly SceneGroup[] = ['sequence', 'trajectory'];

export const isPickedGroup = (group: SceneGroup | undefined): group is SceneGroup =>
  group !== undefined && PickedGroups.includes(group);

/** A picked group row's key (`<structure>/<group>`) read back; undefined for a node's id. */
export function pickedGroup(key: string | undefined): { structure: Ref; group: SceneGroup } | undefined {
  if (!key) return undefined;
  const i = key.lastIndexOf('/');
  const group = key.slice(i + 1) as SceneGroup;
  return i > 0 && isPickedGroup(group) ? { structure: key.slice(0, i), group } : undefined;
}

/** Which structures have frames: a state a structure that moves only when its answer does (not each frame). */
export class FramedStructures {
  readonly #framed = new Map<Ref, ReadonlyState<boolean>>();

  constructor(private readonly plugin: StructPlugin) {}

  /** Whether the structure has frames; `watch` is told the state the answer follows. */
  has(structure: Ref, watch: (state: ReadonlyState<boolean>) => void): boolean {
    const frames = trajectoryOf(this.plugin)?.frames;
    if (!frames) return false;
    let framed = this.#framed.get(structure);
    if (!framed) {
      framed = derive(frames.of(structure), (f) => f.frames > 1);
      this.#framed.set(structure, framed);
    }
    watch(framed);
    return framed.value;
  }

  /** Only these structures are kept: the rest let go (a structure gone). */
  keep(structures: readonly Ref[]) {
    const keep = new Set(structures);
    for (const ref of this.#framed.keys()) if (!keep.has(ref)) this.#framed.delete(ref);
  }

  get count(): number {
    return this.#framed.size;
  }
}
