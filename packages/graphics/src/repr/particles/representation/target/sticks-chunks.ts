/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/**
 * At most this many targets and copies a chunk (one of more copies alone). Why: one made merges its chunk again alone,
 * the poses and bounds of all its copies written again: millions a turn with the large targets of a cell in one
 */
export const SticksChunkLimits = { targets: 64, copies: 1 << 17 };

/**
 * The chunk (a merged object) of each target's sticks, by how many targets and copies it has: a target's kept until it
 * is let go, its place then another's
 */
export function createSticksChunks() {
  const chunks: { targets: number; copies: number }[] = [];
  const placed = new Map<number, { chunk: number; copies: number }>();
  const hasRoom = (chunk: number, copies: number) => {
    const c = chunks[chunk];
    if (!c || c.targets === 0) return true;
    return c.targets < SticksChunkLimits.targets && c.copies + copies <= SticksChunkLimits.copies;
  };
  return {
    /** the chunk of `target` with `copies` */
    get(target: number, copies: number): number {
      let place = placed.get(target);
      if (!place) {
        let chunk = 0;
        while (!hasRoom(chunk, copies)) ++chunk;
        const c = (chunks[chunk] ??= { targets: 0, copies: 0 });
        c.targets += 1;
        c.copies += copies;
        placed.set(target, (place = { chunk, copies }));
      } else if (place.copies !== copies) {
        // kept where it is: its chunk counted right for the next
        chunks[place.chunk].copies += copies - place.copies;
        place.copies = copies;
      }
      return place.chunk;
    },
    delete(target: number) {
      const place = placed.get(target);
      if (!place) return;
      placed.delete(target);
      chunks[place.chunk].targets -= 1;
      chunks[place.chunk].copies -= place.copies;
    },
    clear() {
      chunks.length = 0;
      placed.clear();
    },
  };
}
