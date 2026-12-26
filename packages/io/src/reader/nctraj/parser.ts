/**
 * Copyright (c) 2022-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Task } from '@molstar/core/task';
import type { Mutable } from '@molstar/core/util/type-helpers';
import { NetcdfReader } from '@molstar/io/common/netcdf/reader';
import { ReaderResult as Result } from '../result.js';

export interface NctrajFile {
  coordinates: number[][];
  /** Their `scale_factor` applied, in `velocityUnits` */
  velocities?: number[][];
  /** The unit the file names, `angstrom/picosecond` by the AMBER convention */
  velocityUnits?: string;
  /** Their `scale_factor` applied, in `forceUnits` */
  forces?: number[][];
  /** The unit the file names, `kilocalorie/mole/angstrom` by the AMBER convention */
  forceUnits?: string;
  cell_lengths?: number[][];
  cell_angles?: number[][];
  /** Its `scale_factor` applied, in `timeUnits` */
  time?: number[];
  /** The unit the file names, `picosecond` by the AMBER convention */
  timeUnits?: string;
  timeOffset: number;
  deltaTime: number;
}

async function parseInternal(data: Uint8Array) {
  // http://ambermd.org/netcdf/nctraj.xhtml

  const nc = new NetcdfReader(data);

  const f: Mutable<NctrajFile> = {
    coordinates: [],
    timeOffset: 0,
    deltaTime: 1,
  };

  for (const c of nc.getDataVariable('coordinates')) f.coordinates.push(c);

  const attribute = (variable: string, name: string) =>
    nc.variables?.find((v) => v.name === variable)?.attributes.find((a) => a.name === name)?.value;
  /** A variable of vectors, its scale factor applied */
  const vectors = (variable: string) => {
    const scale: number = attribute(variable, 'scale_factor') ?? 1;
    const ret: number[][] = [];
    for (const v of nc.getDataVariable(variable) as number[][]) ret.push(scale === 1 ? v : v.map((x) => x * scale));
    return ret;
  };

  if (nc.hasDataVariable('velocities')) {
    f.velocities = vectors('velocities');
    f.velocityUnits = attribute('velocities', 'units');
  }

  if (nc.hasDataVariable('forces')) {
    f.forces = vectors('forces');
    f.forceUnits = attribute('forces', 'units');
  }

  if (nc.hasDataVariable('cell_lengths')) {
    const cell_lengths: number[][] = [];
    for (const l of nc.getDataVariable('cell_lengths')) cell_lengths.push(l);
    f.cell_lengths = cell_lengths;
  }

  if (nc.hasDataVariable('cell_angles')) {
    const cell_angles: number[][] = [];
    for (const a of nc.getDataVariable('cell_angles')) cell_angles.push(a);
    f.cell_angles = cell_angles;
  }

  if (nc.hasDataVariable('time')) {
    const time: number[] = [];
    const scale: number = attribute('time', 'scale_factor') ?? 1;
    for (const t of nc.getDataVariable('time')) time.push(t * scale);
    f.time = time;
    f.timeUnits = attribute('time', 'units');
  }

  if (f.time) {
    if (f.time.length >= 1) {
      f.timeOffset = f.time[0];
    }
    if (f.time.length >= 2) {
      f.deltaTime = f.time[1] - f.time[0];
    }
  }

  return f;
}

export function parseNctraj(data: Uint8Array) {
  return Task.create<Result<NctrajFile>>('Parse NCTRAJ', async (ctx) => {
    try {
      ctx.update({ canAbort: true, message: 'Parsing trajectory...' });
      const file = await parseInternal(data);
      return Result.success(file);
    } catch (e) {
      return Result.error('' + e);
    }
  });
}
