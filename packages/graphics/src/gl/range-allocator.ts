/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/**
 * Ranges of a fixed capacity: first fit from a list of free ranges sorted by offset, merged with their neighbors when
 * freed. Sizes and offsets are multiples of `alignment`, in units of the caller (bytes, elements)
 */
export interface RangeAllocator {
  readonly capacity: number;
  /** units in use */
  readonly used: number;
  /** the offset of a range of `size` units, -1 where none fits */
  allocate(size: number): number;
  /** whether a range of `size` units fits, with the capacity grown to `capacity` (by default as it is) */
  fits(size: number, capacity?: number): boolean;
  free(offset: number, size: number): void;
  /** `capacity` larger (none smaller): the units past the old free, merged with a free range ending there */
  grow(capacity: number): void;
  /** where the last range in use ends: the capacity without the free range ending at it */
  readonly end: number;
  /** `capacity` smaller, not under `end` (none larger): the free units past it dropped */
  shrink(capacity: number): void;
}

export function createRangeAllocator(initialCapacity: number, alignment: number): RangeAllocator {
  let capacity = initialCapacity;
  // free ranges by offset, as pairs in one array: [offset, size, offset, size, ...]
  const free: number[] = capacity > 0 ? [0, capacity] : [];
  let used = 0;
  const align = (n: number) => Math.ceil(n / alignment) * alignment;
  return {
    get capacity() {
      return capacity;
    },
    get used() {
      return used;
    },
    allocate(size) {
      const n = align(Math.max(size, 1));
      for (let i = 0, il = free.length; i < il; i += 2) {
        if (free[i + 1] < n) continue;
        const offset = free[i];
        if (free[i + 1] === n) free.splice(i, 2);
        else {
          free[i] += n;
          free[i + 1] -= n;
        }
        used += n;
        return offset;
      }
      return -1;
    },
    fits(size, grownCapacity = capacity) {
      const n = align(Math.max(size, 1));
      const extra = Math.max(0, grownCapacity - capacity);
      // the growth's units appended to the free range ending at the old capacity, or a range of their own
      let tail = extra;
      for (let i = 0, il = free.length; i < il; i += 2) {
        if (free[i + 1] >= n) return true;
        if (free[i] + free[i + 1] === capacity) tail += free[i + 1];
      }
      return tail >= n;
    },
    free(offset, size) {
      const n = align(Math.max(size, 1));
      used -= n;
      // the first free range after it, searched: thousands of ranges are freed one by one
      let lo = 0;
      let hi = free.length / 2;
      while (lo < hi) {
        const mid = (lo + hi) >> 1;
        if (free[mid * 2] < offset) lo = mid + 1;
        else hi = mid;
      }
      const i = lo * 2;
      const mergesBefore = i > 0 && free[i - 2] + free[i - 1] === offset;
      const mergesAfter = i < free.length && offset + n === free[i];
      if (mergesBefore && mergesAfter) {
        free[i - 1] += n + free[i + 1];
        free.splice(i, 2);
      } else if (mergesBefore) {
        free[i - 1] += n;
      } else if (mergesAfter) {
        free[i] = offset;
        free[i + 1] += n;
      } else {
        free.splice(i, 0, offset, n);
      }
    },
    grow(size) {
      if (size <= capacity) return;
      const n = size - capacity;
      const last = free.length - 2;
      if (last >= 0 && free[last] + free[last + 1] === capacity) free[last + 1] += n;
      else free.push(capacity, n);
      capacity = size;
    },
    get end() {
      const last = free.length - 2;
      return last >= 0 && free[last] + free[last + 1] === capacity ? free[last] : capacity;
    },
    shrink(size) {
      const last = free.length - 2;
      if (last < 0 || free[last] + free[last + 1] !== capacity) return;
      const n = Math.max(align(size), free[last]);
      if (n >= capacity) return;
      if (n === free[last]) free.length = last;
      else free[last + 1] = n - free[last];
      capacity = n;
    },
  };
}
