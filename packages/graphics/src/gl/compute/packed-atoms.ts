/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { Vec3 } from '@molstar/core/math/linear-algebra';
import type { ComputeContext, StorageBuffer } from '../compute.js';

/** Bytes an atom of `PackedAtoms.data` */
export const PackedAtomBytes = 8;

/**
 * Atoms as a pack has them, read by the kernels as they are: `data` int16 x, y, z and the type (uint16 bits) an atom,
 * a position `origin + q * scale`, a radius `radii[type]`
 */
export interface PackedAtoms {
  readonly count: number;
  readonly data: Int16Array;
  readonly origin: Vec3;
  readonly scale: number;
  readonly radii: Float32Array;
}

/** The smallest buffer of a store */
const LeastBytes = 1 << 20;

/** What it grows by at least: not doubled, half of a large one would be unused, and a copy on the GPU is cheap */
const GrowthBytes = 1 << 24;

/**
 * Packed atoms kept on the GPU, in one buffer (the atoms of a dispatch's units are read through one binding): each
 * uploaded when first asked for, by its `data`. The buffer grows as needed, its contents copied there on the GPU, up to
 * the largest a kernel binds
 */
export interface PackedAtomStore {
  /**
   * The buffer holding all of `list` and each one's first atom there; none where they do not fit, or once disposed. For
   * commands recorded without awaiting in between: the buffer may be another after the next call
   */
  get(
    compute: ComputeContext,
    list: readonly PackedAtoms[],
  ): { readonly buffer: StorageBuffer; readonly starts: readonly number[] } | undefined;
  /** Lets go of the atoms but those `isUsed` once they are half of what is held: the rest uploaded again as asked for */
  trim(isUsed: (data: Int16Array) => boolean): void;
  getByteCount(): number;
  /** Lets go of all atoms: uploaded again as asked for */
  clear(): void;
  /** For good: a surface still being made may ask for its atoms after its list is gone */
  dispose(): void;
}

export function createPackedAtomStore(): PackedAtomStore {
  let buffer: StorageBuffer | undefined;
  /** the atoms held */
  let used = 0;
  let disposed = false;
  const starts = new Map<Int16Array, number>();

  function clear() {
    buffer?.destroy();
    buffer = undefined;
    used = 0;
    starts.clear();
  }

  return {
    get(compute, list) {
      if (disposed) return undefined;
      // of a context replaced (a restore, a backend switch): gone with it
      if (buffer && !compute.ownsBuffer(buffer)) clear();
      const missing = new Set<PackedAtoms>();
      const added = new Set<Int16Array>();
      let count = used;
      for (const atoms of list) {
        if (starts.has(atoms.data) || added.has(atoms.data)) continue;
        added.add(atoms.data);
        missing.add(atoms);
        count += atoms.count;
      }
      const bytes = count * PackedAtomBytes;
      if (!buffer || buffer.byteLength < bytes) {
        const most = Math.floor(compute.maxStorageBufferSize / PackedAtomBytes) * PackedAtomBytes;
        if (bytes > most) return undefined;
        const grown = compute.createBuffer(
          Math.min(most, Math.max(LeastBytes, bytes, buffer ? buffer.byteLength + GrowthBytes : 0)),
          'packed atoms',
        );
        if (buffer) {
          if (used > 0) buffer.copyTo(grown, 0, 0, used * PackedAtomBytes);
          // once the copy is submitted
          buffer.destroy();
        }
        buffer = grown;
      }
      for (const { data, count: n } of missing) {
        if (n > 0) buffer.write(data.subarray(0, n * 4), used * PackedAtomBytes);
        starts.set(data, used);
        used += n;
      }
      return { buffer, starts: list.map((atoms) => starts.get(atoms.data)!) };
    },
    trim(isUsed) {
      let live = 0;
      for (const data of starts.keys()) if (isUsed(data)) live += data.length / 4;
      if (live * 2 < used) clear();
    },
    getByteCount: () => buffer?.byteLength ?? 0,
    clear,
    dispose() {
      disposed = true;
      clear();
    },
  };
}
