/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { StorageBuffer } from './compute.js';
import { CulledRegionAnyLevel } from './culled-data.js';
import { IndirectRecordBytes, type MultiDrawBaseData } from './render-item.js';

/**
 * The copies a view draws at each level of detail, by the kind of geometry (`dGeometryType`: 'spheres', 'mesh',
 * 'textureMesh', 'tubes', ...): `levels[kind][level]`, the level as `RendererProps.debugLevels` tints it, 0 the finest
 * and what has no levels. A copy is an instance of an object: drawn by several objects (a structure's atoms and bonds)
 * it counts once each; listed at two levels (a band where one fades into another) at both (`levels-of-detail.md §9`)
 */
export type DrawnLevels = { readonly [kind: string]: readonly number[] };

/** The members of a merged object its draws are of (segments), each with levels of its own */
export interface DrawnSegments {
  /**
   * the level of the geometry `segment` draws over the range of level `j` (`LodLevelsValue`'s `level`: a finer or a
   * coarser one's where none is made at it); none: the list's
   */
  getLevel(segment: number, j: number): number | undefined;
  /** the segment of an instance (a list's of the CPU's culling, `baseInstances`) */
  ofInstance(instance: number): number;
  /**
   * the segment of an instance by what `classIndices` hold of it (`CulledData`), of the slots as they are now: taken
   * before the indices are read back, which may take the object's next update
   */
  getOfSlot(): (slot: number) => number;
  /** the instances drawn by a list whose records are of several segments each (`MergedCuller.getClassIndices`) */
  classIndices(list: MultiDrawBaseData): StorageBuffer | undefined;
  /** where the cull counted them by segment itself (`MergedCuller.getClassCounts`): not read an instance at a time */
  classCounts?(list: MultiDrawBaseData): { counts: StorageBuffer; of: readonly ClassCount[] } | undefined;
}

/** A segment's instances drawn by a list of classes: their count word `word` of a buffer */
export interface ClassCount {
  readonly segment: number;
  readonly word: number;
}

/** An object's draws: its lists (an instance count a draw), or its instances where it draws them all by no list */
export interface ObjectDraws {
  readonly kind: string;
  readonly lists?: readonly MultiDrawBaseData[];
  readonly segments?: DrawnSegments;
  readonly instanceCount: number;
}

function getListValue(list: MultiDrawBaseData, uniform: string) {
  for (const [name, cell] of list.uniforms) if (name === uniform) return cell.ref.value as number;
  return undefined;
}

/**
 * The copies `draws` draw at each level: a merged object's by the level each member draws, not the list's
 * (`uLodIndex`, the first member's). The lists read before it returns (the next cull writes them again), the records
 * written on the GPU read back, a buffer once
 */
export async function readDrawnLevels(draws: Iterable<ObjectDraws>): Promise<DrawnLevels> {
  const levels: { [kind: string]: number[] } = {};
  const add = (kind: string, level: number, copies: number) => {
    const of = (levels[kind] ??= []);
    while (of.length <= level) of.push(0);
    of[level] += copies;
  };
  const reads: Promise<void>[] = [];
  const buffers = new Map<StorageBuffer, Promise<Uint32Array>>();
  const readBuffer = (buffer: StorageBuffer) => {
    let read = buffers.get(buffer);
    if (!read) {
      // quiet: no frame depends on it (`PendingWork.track`)
      read = buffer.readAsync(undefined, undefined, true).then((data) => new Uint32Array(data));
      buffers.set(buffer, read);
    }
    return read;
  };
  for (const { kind, lists, segments, instanceCount } of draws) {
    if (!lists) {
      add(kind, 0, instanceCount);
      continue;
    }
    for (const list of lists) {
      const { count, indirect } = list;
      // the level of the list (what the tint shows), and the range it is drawn over
      const level = Math.max(0, getListValue(list, 'uLodIndex') ?? 0);
      const j = getListValue(list, 'uLodLevel');
      const levelOf = new Map<number, number>();
      /** as made now: read before the records are */
      const getLevel = (segment: number) => {
        let of = levelOf.get(segment);
        if (of === undefined) {
          of = (j === undefined ? undefined : segments?.getLevel(segment, j)) ?? level;
          levelOf.set(segment, of);
        }
        return of;
      };
      add(kind, level, 0);
      if (!indirect) {
        for (let i = 0; i < count; ++i) {
          const of = segments ? getLevel(segments.ofInstance(list.baseInstances[i])) : level;
          add(kind, of, list.instanceCounts[i]);
        }
      } else if (count > 0) {
        const classed = segments?.classCounts?.(list);
        if (classed) {
          for (const { segment } of classed.of) getLevel(segment);
          reads.push(
            readBuffer(classed.counts).then((counts) => {
              for (const { segment, word } of classed.of) add(kind, getLevel(segment), counts[word]);
            }),
          );
          continue;
        }
        const words = (indirect.indexed ? IndirectRecordBytes.indexed : IndirectRecordBytes.vertex) / 4;
        const first = indirect.byteOffset / 4;
        const records = indirect.records?.slice(0, count) ?? Uint32Array.from({ length: count }, (_, i) => i);
        const indices = segments?.classIndices(list);
        const instances = indices && readBuffer(indices);
        const ofSlot = indices && segments!.getOfSlot();
        if (segments && !indices) for (const r of records) getLevel(r);
        reads.push(
          Promise.all([readBuffer(indirect.buffer), instances]).then(([args, drawn]) => {
            for (const r of records) {
              // a record's instance count its second word, indexed or not; its first instance its last
              const o = first + r * words;
              const copies = args[o + 1];
              // of no indices: drawn by another object (a page store's, of another arena)
              if (args[o] === 0) continue;
              if (!segments) add(kind, level, copies);
              else if (!drawn) add(kind, getLevel(r), copies);
              else {
                const base = args[o + words - 1];
                for (let i = base; i < base + copies; ++i) {
                  add(kind, getLevel(ofSlot!(drawn[i] & ~CulledRegionAnyLevel)), 1);
                }
              }
            }
          }),
        );
      }
    }
  }
  await Promise.all(reads);
  return levels;
}
