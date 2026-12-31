/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ValueCell } from '@molstar/core/util/value-cell';
import { getSurfaceBytes } from '../../../structure/visual/util/surface-levels.js';

/** the merged group of far-only targets' surfaces once made (`farOnly`) */
const NearGroup = 'near';
/**
 * the far-only targets' surfaces merged by this many a group (`NearGroup` and a chunk) and as many bytes, their copies'
 * with them (`getNearBytes`): a target made, or let go, merges its chunk again alone, not every surface made (a cell's
 * thousands, their copies millions). By bytes too: a chunk of the finest surfaces, or of a molecule's hundred thousand
 * copies, would take a second each time one more is made
 */
const NearChunkTargets = 64;
const NearChunkBytes = 32 * 1024 * 1024;
/** a near copy's bytes counted against `lodNearMemory` with its surface's (its transform and its instance's data) */
const NearCopyBytes = 80;
export const isNearGroup = (group: string | undefined) => group !== undefined && group.startsWith(NearGroup);

/** a made far-only target's surface and its near copies (`NearCopyBytes`), against `lodNearMemory` */
export function getNearBytes(values: object) {
  const copies = (values as { instanceCount?: ValueCell<number> }).instanceCount?.ref.value ?? 0;
  return getSurfaceBytes(values as never) + copies * NearCopyBytes;
}

/** the chunks the far-only targets' surfaces are merged in (`NearChunkTargets`, `NearChunkBytes`) */
export function createNearChunks() {
  /** a far-only target's chunk (`NearChunkTargets`, `NearChunkBytes`), and of how many bytes it was taken for */
  const chunkOf = new Map<number, { readonly chunk: number; readonly bytes: number }>();
  const chunks: { targets: number; bytes: number }[] = [];
  /** the group of a target's surface as made: in a chunk with room for it, the first */
  function getGroup(id: number, values: object) {
    free(id);
    const bytes = getNearBytes(values);
    let i = 0;
    for (; i < chunks.length; ++i) {
      const { targets, bytes: filled } = chunks[i];
      if (targets === 0 || (targets < NearChunkTargets && filled + bytes <= NearChunkBytes)) break;
    }
    const chunk = (chunks[i] ??= { targets: 0, bytes: 0 });
    chunk.targets += 1;
    chunk.bytes += bytes;
    chunkOf.set(id, { chunk: i, bytes });
    return `${NearGroup}${i}`;
  }
  function free(id: number) {
    const taken = chunkOf.get(id);
    if (!taken) return;
    chunkOf.delete(id);
    chunks[taken.chunk].targets -= 1;
    chunks[taken.chunk].bytes -= taken.bytes;
  }
  function clear() {
    chunkOf.clear();
    chunks.length = 0;
  }
  return { getGroup, free, clear };
}
