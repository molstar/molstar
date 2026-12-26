/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ReaderResult as Result } from '../result.js';
import { Task } from '@molstar/core/task';
import type { Mutable, FiniteArray } from '@molstar/core/util/type-helpers';
import { uint8ToString } from '@molstar/io/common/binary';

export interface DcdHeader {
  readonly NSET: number;
  readonly ISTART: number;
  readonly NSAVC: number;
  readonly NAMNF: number;
  readonly DELTA: number;
  readonly TITLE: string;
  readonly NATOM: number;
}

export interface DcdFrame {
  readonly elementCount: number;

  // positions
  readonly x: ArrayLike<number>;
  readonly y: ArrayLike<number>;
  readonly z: ArrayLike<number>;

  // optional cell
  readonly cell?: FiniteArray<number, 6>;
}

export interface DcdFile {
  readonly header: DcdHeader;
  readonly frames: DcdFrame[];
}

export function _parseDcd(data: Uint8Array): DcdFile {
  // http://www.ks.uiuc.edu/Research/vmd/plugins/molfile/dcdplugin.html

  // The DCD format is structured as follows
  //   (FORTRAN UNFORMATTED, with Fortran data type descriptions):
  // HDR     NSET    ISTRT   NSAVC   5-ZEROS NATOM-NFREAT    DELTA   9-ZEROS
  // `CORD'  #files  step 1  step    zeroes  (zero)          timestep  (zeroes)
  //                         interval
  // C*4     INT     INT     INT     5INT    INT             DOUBLE  9INT
  // ==========================================================================
  // NTITLE          TITLE
  // INT (=2)        C*MAXTITL
  //                 (=32)
  // ==========================================================================
  // NATOM
  // #atoms
  // INT
  // ==========================================================================
  // X(I), I=1,NATOM         (DOUBLE)
  // Y(I), I=1,NATOM
  // Z(I), I=1,NATOM
  // ==========================================================================

  // the bytes may be a view (a file inside an archive) at any offset: the coordinates below are views on them in turn
  // (`new`, not `slice`: a Node `Buffer`'s is a view)
  if (data.byteOffset % 4 !== 0) data = new Uint8Array(data);
  /** The file as it is: its text in its own order, its doubles in the file's. */
  const file = data;
  let dv = new DataView(data.buffer, data.byteOffset, data.byteLength);

  const header: Mutable<DcdHeader> = Object.create(null);
  const frames: DcdFrame[] = [];

  let nextPos = 0;

  // header block

  let intView = new Int32Array(data.buffer, data.byteOffset, 23);
  const ef = intView[0] !== dv.getInt32(0); // endianess flag
  // swap byte order when big endian (84 indicates little endian)
  if (intView[0] !== 84) {
    // in a copy: the file's bytes stay as they are
    data = new Uint8Array(data);
    dv = new DataView(data.buffer, data.byteOffset, data.byteLength);
    intView = new Int32Array(data.buffer, data.byteOffset, 23);
    const n = data.byteLength - 3;
    for (let i = 0; i < n; i += 4) {
      dv.setUint32(i, dv.getUint32(i), true);
    }
  }
  // (a double is two words: swapped word by word, its halves would change places)
  const fileView = new DataView(file.buffer, file.byteOffset, file.byteLength);
  const isLittle = fileView.getInt32(0, true) === 84;
  const float64 = (at: number) => fileView.getFloat64(at, isLittle);
  if (intView[0] !== 84) {
    throw new Error('dcd bad format, header block start');
  }

  // format indicator, should read 'CORD'
  const formatString = String.fromCharCode(file[4], file[5], file[6], file[7]);
  if (formatString !== 'CORD') {
    throw new Error('dcd bad format, format string');
  }
  let isCharmm = false;
  let extraBlock = false;
  let fourDims = false;
  // version field in charmm, unused in X-PLOR
  if (intView[21] !== 0) {
    isCharmm = true;
    if (intView[12] !== 0) extraBlock = true;
    if (intView[13] === 1) fourDims = true;
  }
  header.NSET = intView[2];
  header.ISTART = intView[3];
  header.NSAVC = intView[4];
  header.NAMNF = intView[10];

  if (isCharmm) {
    header.DELTA = dv.getFloat32(44, ef);
  } else {
    header.DELTA = float64(44);
  }

  if (intView[22] !== 84) {
    throw new Error('dcd bad format, header block end');
  }
  nextPos = nextPos + 21 * 4 + 8;

  // title block

  const titleEnd = dv.getInt32(nextPos, ef);
  const titleStart = nextPos + 1;
  if ((titleEnd - 4) % 80 !== 0) {
    throw new Error('dcd bad format, title block start');
  }
  header.TITLE = uint8ToString(file.subarray(nextPos + 8, nextPos + 4 + titleEnd));
  if (dv.getInt32(titleStart + titleEnd + 4 - 1, ef) !== titleEnd) {
    throw new Error('dcd bad format, title block end');
  }

  nextPos = nextPos + titleEnd + 8;

  // natom block

  if (dv.getInt32(nextPos, ef) !== 4) {
    throw new Error('dcd bad format, natom block start');
  }
  header.NATOM = dv.getInt32(nextPos + 4, ef);
  if (dv.getInt32(nextPos + 8, ef) !== 4) {
    throw new Error('dcd bad format, natom block end');
  }
  nextPos = nextPos + 4 + 8;

  // fixed atoms block

  if (header.NAMNF > 0) {
    // TODO read coordinates and indices of fixed atoms
    throw new Error('dcd format with fixed atoms unsupported, aborting');
  }

  // frames
  const natom = header.NATOM;
  const natom4 = natom * 4;

  for (let i = 0, n = header.NSET; i < n; ++i) {
    const frame: Mutable<DcdFrame> = Object.create(null);
    frame.elementCount = natom;

    if (extraBlock) {
      nextPos += 4; // block start
      frame.cell = [
        float64(nextPos),
        float64(nextPos + 8),
        float64(nextPos + 2 * 8),
        float64(nextPos + 3 * 8),
        float64(nextPos + 4 * 8),
        float64(nextPos + 5 * 8),
      ] as const;
      nextPos += 48;
      nextPos += 4; // block end
    }

    // xyz coordinates
    for (let j = 0; j < 3; ++j) {
      if (dv.getInt32(nextPos, ef) !== natom4) {
        throw new Error(`dcd bad format, coord block start: ${i}, ${j}`);
      }
      nextPos += 4; // block start
      const c = new Float32Array(data.buffer, data.byteOffset + nextPos, natom);
      if (j === 0) frame.x = c;
      else if (j === 1) frame.y = c;
      else frame.z = c;

      nextPos += natom4;
      if (dv.getInt32(nextPos, ef) !== natom4) {
        throw new Error(`dcd bad format, coord block end: ${i}, ${j}`);
      }
      nextPos += 4; // block end
    }

    if (fourDims) {
      const bytes = dv.getInt32(nextPos, ef);
      nextPos += 4 + bytes + 4; // block start + skip + block end
    }

    frames.push(frame);
  }
  return { header, frames };
}

export function parseDcd(data: Uint8Array) {
  return Task.create<Result<DcdFile>>('Parse DCD', async (ctx) => {
    try {
      const dcdFile = _parseDcd(data);
      return Result.success(dcdFile);
    } catch (e) {
      return Result.error(e);
    }
  });
}
