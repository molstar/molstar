/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Adam Midlik <midlik@gmail.com>
 */

import type { Box3D } from '@molstar/core/math/geometry';
import type { Vec3 } from '@molstar/core/math/linear-algebra';
import { urlCombine } from '@molstar/core/util/url';
import { type TypedArrayValueArray, TypedArrayValueType } from '@molstar/io/common/typed-array';

/** A map a volume server holds */
export interface VolumeServerEntry {
  /** The server's URL, with or without a slash at its end */
  serverUrl: string;
  /** Which of the server's sources holds the map: `'x-ray'`, `'em'` or another it is configured with */
  source: string;
  /** The map's id in its source; any case */
  id: string;
}

/** The URL of the map's header (JSON, a `VolumeServerHeader`) */
export function getVolumeServerHeaderUrl({ serverUrl, source, id }: VolumeServerEntry) {
  return urlCombine(serverUrl, `${source}/${id.toLowerCase()}`);
}

/** The URL of the whole map at a detail level, an index of the header's `availablePrecisions` */
export function getVolumeServerCellUrl(entry: VolumeServerEntry, detail: number) {
  return `${getVolumeServerHeaderUrl(entry)}/cell?detail=${detail}`;
}

/** The URL of the map in a Cartesian box, rounded to 0.001 Å, at a detail level as `getVolumeServerCellUrl`'s */
export function getVolumeServerBoxUrl(entry: VolumeServerEntry, box: Box3D, detail: number) {
  return `${getVolumeServerHeaderUrl(entry)}/box/${corner(box.min)}/${corner(box.max)}?detail=${detail}`;
}

function corner(v: Vec3) {
  return v.map((x) => Math.round(1000 * x) / 1000).join(',');
}

export interface VolumeServerHeader {
  /** Format version number  */
  formatVersion: string;

  /** Axis order from the fastest to slowest moving (0, 1, 2 for a, b, c), as CCP4's MAPC, MAPR, MAPS */
  axisOrder: number[];

  /** Origin in fractional coordinates, in axisOrder */
  origin: number[];

  /** Dimensions in fractional coordinates, in axisOrder */
  dimensions: number[];

  spacegroup: VolumeServerHeader.Spacegroup;
  channels: string[];

  /** Determines the data type of the values */
  valueType: VolumeServerHeader.ValueType;

  /** The value are stored in blockSize^3 cubes */
  blockSize: number;
  sampling: VolumeServerHeader.Sampling[];

  /** Precision data the server can show. */
  availablePrecisions: VolumeServerHeader.DetailLevel[];

  isAvailable: boolean;
}

export namespace VolumeServerHeader {
  /** The types a map is packed in: every one the server reads */
  export type ValueType = TypedArrayValueType;
  export const ValueType = TypedArrayValueType;

  export type ValueArray = TypedArrayValueArray;

  export type DetailLevel = { precision: number; maxVoxels: number };

  export interface Spacegroup {
    number: number;
    size: number[];
    angles: number[];
    /** Determine if the data should be treated as periodic or not. (e.g. X-ray = periodic, EM = not periodic) */
    isPeriodic: boolean;
  }

  export interface ValuesInfo {
    mean: number;
    sigma: number;
    min: number;
    max: number;
  }

  export interface Sampling {
    byteOffset: number;

    /** How many values along each axis were collapsed into 1 */
    rate: number;
    valuesInfo: ValuesInfo[];

    /** Number of samples along each axis, in axisOrder  */
    sampleCount: number[];
  }
}
