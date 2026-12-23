/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ValueCell } from '@molstar/core/util';
import { isArenaValues, type MergeRecord } from './merge-key.js';

export type Cell = ValueCell<any>;

/** The cells of a member `sync` reads, see `getMemberCells` */
export interface MemberCells {
  readonly instanceCount: Cell;
  readonly uGroupCount: Cell;
  readonly uVertexCount: Cell;
  readonly drawCount: Cell;
  readonly aTransform: Cell;
  readonly aInstance: Cell;
  readonly boundingSphere: Cell;
  readonly invariantBoundingSphere: Cell;
  readonly markerStatus: Cell;
  readonly markerAverage: Cell;
  readonly transparencyAverage: Cell;
  readonly transparencyMin: Cell;
  readonly emissiveAverage: Cell;
  readonly wiggleAverage: Cell;
  readonly hasReflection: Cell;
  readonly lodLevels: Cell | undefined;
  /** spheres' quantized centers' origin and scale (`dSites`), in the segment data */
  readonly uSiteOrigin: Cell | undefined;
  readonly uSiteScale: Cell | undefined;
  /** a surface's page table's base in its arena's table buffer (`dIsoArena`), in the segment data */
  readonly uIsoTableBase: Cell | undefined;
  /** the vertices a surface's table has pages for (`dIsoArena`): its data's vertices, see `getDataVertexCount` */
  readonly uIsoVertexCapacity: Cell | undefined;
  /** a surface's draw arguments (`dIsoArena`): its count read back, what its segment draws (`Merged.drawnCounts`) */
  readonly drawIndirect: Cell | undefined;
  readonly elements: Cell | undefined;
}

/** The cells of `v`: they stay for the values' lifetime (updates replace their values, not the cells) */
export function getMemberCells(v: MergeRecord, hasElements: boolean): MemberCells {
  return {
    instanceCount: v.instanceCount,
    uGroupCount: v.uGroupCount,
    uVertexCount: v.uVertexCount,
    drawCount: v.drawCount,
    aTransform: v.aTransform,
    aInstance: v.aInstance,
    boundingSphere: v.boundingSphere,
    invariantBoundingSphere: v.invariantBoundingSphere,
    markerStatus: v.markerStatus,
    markerAverage: v.markerAverage,
    transparencyAverage: v.transparencyAverage,
    transparencyMin: v.transparencyMin,
    emissiveAverage: v.emissiveAverage,
    wiggleAverage: v.wiggleAverage,
    hasReflection: v.hasReflection,
    lodLevels: v.lodLevels,
    uSiteOrigin: (v as { uSiteOrigin?: Cell }).uSiteOrigin,
    uSiteScale: (v as { uSiteScale?: Cell }).uSiteScale,
    uIsoTableBase: (v as { uIsoTableBase?: Cell }).uIsoTableBase,
    uIsoVertexCapacity: (v as { uIsoVertexCapacity?: Cell }).uIsoVertexCapacity,
    drawIndirect: (v as { drawIndirect?: Cell }).drawIndirect,
    elements: hasElements ? v.elements : undefined,
  };
}

/**
 * The vertices of a member's data by vertex (`vertex`, `vertexInstance`): a surface in the arena's its table's capacity
 * (`uIsoVertexCapacity`, its count on the GPU; `uVertexCount` its drawn indices), indexed by its index in the surface
 * (`isoLocalIndex`); the vertex count otherwise
 */
export function getDataVertexCount(v: MergeRecord): number {
  const capacity = (v as { uIsoVertexCapacity?: ValueCell<number> }).uIsoVertexCapacity;
  return capacity && isArenaValues(v) ? capacity.ref.value : v.uVertexCount.ref.value;
}

/** A member's page table's base in the arena's table buffer (`uIsoTableBase`), 0 without */
export function getIsoTableBase(v: MergeRecord) {
  return ((v as { uIsoTableBase?: ValueCell<number> }).uIsoTableBase?.ref.value as number | undefined) ?? 0;
}

/** The versions of a member's sites' origin and scale (`MemberCells`), one number: -1 without */
export function getSitesVersion(c: MemberCells) {
  return c.uSiteOrigin && c.uSiteScale ? c.uSiteOrigin.ref.version * 0x100000 + c.uSiteScale.ref.version : -1;
}

/** The versions of a member's cells `sync` saw last (-1: none); of its attributes and textures in flat arrays */
export function createMemberVersions() {
  return {
    aTransform: -1,
    aInstance: -1,
    boundingSphere: -1,
    invariantBoundingSphere: -1,
    markerStatus: -1,
    markerAverage: -1,
    transparencyAverage: -1,
    transparencyMin: -1,
    emissiveAverage: -1,
    wiggleAverage: -1,
    hasReflection: -1,
    lodLevels: -1,
    sites: -1,
    isoTableBase: -1,
    drawIndirect: -1,
    elements: -1,
  };
}
