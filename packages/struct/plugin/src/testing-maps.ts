/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Small maps made in code (plugin › Testing): a CCP4 map, a density server's header and answer, each a Gaussian blob;
// no file read, so the browser's stories serve them too (a recorded density stream).

import { encodeMsgPack } from '@molstar/core/data/msgpack';

/** A Gaussian blob of height `peak` on an n³ grid (x fastest), with its statistics. */
function blob(n: number, peak: number) {
  const values = new Float32Array(n * n * n);
  const c = (n - 1) / 2;
  let min = Infinity;
  let max = -Infinity;
  let sum = 0;
  for (let z = 0, i = 0; z < n; z++)
    for (let y = 0; y < n; y++)
      for (let x = 0; x < n; x++, i++) {
        const d2 = (x - c) ** 2 + (y - c) ** 2 + (z - c) ** 2;
        const v = peak * Math.exp(-d2 / 4);
        values[i] = v;
        min = Math.min(min, v);
        max = Math.max(max, v);
        sum += v;
      }
  const mean = sum / values.length;
  let sq = 0;
  for (const v of values) sq += (v - mean) ** 2;
  return { values, min, max, mean, sigma: Math.sqrt(sq / values.length) };
}

/**
 * A CCP4 map (little endian, mode 2) of a Gaussian blob of height `peak` on an n³ grid (9³: its peak on a grid point),
 * `cell` Å a side: the 1,024-byte header and float32 values.
 */
export function ccp4Map(name: string, o: { n?: number; peak?: number; cell?: number } = {}) {
  const n = o.n ?? 9;
  const cell = o.cell ?? 16;
  const { values, min, max, mean } = blob(n, o.peak ?? 1);
  const bytes = new Uint8Array(1024 + values.byteLength);
  const view = new DataView(bytes.buffer);
  const int = (w: number, v: number) => view.setInt32(w * 4, v, true);
  const float = (w: number, v: number) => view.setFloat32(w * 4, v, true);
  for (const [w, v] of [n, n, n, 2, 0, 0, 0, n, n, n].entries()) int(w, v);
  for (const [w, v] of [cell, cell, cell, 90, 90, 90].entries()) float(10 + w, v);
  int(16, 1);
  int(17, 2);
  int(18, 3);
  float(19, min);
  float(20, max);
  float(21, mean);
  int(22, 1);
  int(23, 0);
  bytes.set([77, 65, 80, 32], 52 * 4); // 'MAP '
  bytes.set([68, 65, 0, 0], 53 * 4); // little endian
  bytes.set(new Uint8Array(values.buffer), 1024);
  return { name, bytes };
}

/**
 * A density server's answer to a `cell` query (BinaryCIF, its `SERVER` block, then one block a channel: `2FO-FC` and
 * `FO-FC` for X-ray, `EM` otherwise), each a Gaussian blob on an n³ grid: what a `dscif` load reads.
 */
export function densityServerCif(o: { n?: number; channels?: readonly string[] } = {}): Uint8Array {
  const n = o.n ?? 9;
  const { values, min, max, mean, sigma } = blob(n, 1);
  /** A float column: its values as little-endian float32 bytes (the reader's `ByteArray`, type 32). */
  const column = (name: string, data: ArrayLike<number>) => {
    const f = Float32Array.from(data);
    return {
      name,
      data: { encoding: [{ kind: 'ByteArray', type: 32 }], data: new Uint8Array(f.buffer) },
      mask: null,
    };
  };
  const vector = (name: string, v: readonly number[]) => v.map((x, i) => column(`${name}[${i}]`, [x]));
  const info = [
    column('name', [0]),
    ...vector('axis_order', [0, 1, 2]),
    ...vector('origin', [0, 0, 0]),
    ...vector('dimensions', [1, 1, 1]),
    column('sample_rate', [1]),
    ...vector('sample_count', [n, n, n]),
    column('spacegroup_number', [1]),
    ...vector('spacegroup_cell_size', [16, 16, 16]),
    ...vector('spacegroup_cell_angles', [90, 90, 90]),
    ...(['mean', 'sigma', 'min', 'max'] as const).flatMap((k) => {
      const v = { mean, sigma, min, max }[k];
      return [column(`${k}_source`, [v]), column(`${k}_sampled`, [v])];
    }),
  ];
  const block = (header: string) => ({
    header,
    categories: [
      { name: '_volume_data_3d_info', rowCount: 1, columns: info },
      { name: '_volume_data_3d', rowCount: values.length, columns: [column('values', values)] },
    ],
  });
  const channels = o.channels ?? ['2FO-FC', 'FO-FC'];
  return encodeMsgPack({
    version: '0.3.0',
    encoder: 'struct-plugin testing',
    dataBlocks: [{ header: 'SERVER', categories: [] }, ...channels.map(block)],
  });
}

/**
 * A density server's header for an X-ray entry (its `x-ray/<id>` answer): two channels (2Fo-Fc, Fo-Fc) on a 9³ grid in
 * a 16 Å cell, `details` detail levels; `em`: one channel.
 */
export function densityServerHeader(o: { details?: number; em?: boolean } = {}): string {
  const n = 9;
  const { min, max, mean, sigma } = blob(n, 1);
  const info = { min, max, mean, sigma };
  return JSON.stringify({
    formatVersion: '1.0.0',
    axisOrder: [0, 1, 2],
    origin: [0, 0, 0],
    dimensions: [1, 1, 1],
    spacegroup: { number: 1, size: [16, 16, 16], angles: [90, 90, 90], isPeriodic: false },
    channels: o.em ? ['EM'] : ['2FO-FC', 'FO-FC'],
    valueType: 'float32',
    blockSize: 96,
    sampling: [{ byteOffset: 0, rate: 1, sampleCount: [n, n, n], valuesInfo: o.em ? [info] : [info, info] }],
    availablePrecisions: Array.from({ length: o.details ?? 2 }, (_, i) => ({
      precision: i,
      maxVoxels: 1_000_000 * 8 ** i,
    })),
    isAvailable: true,
  });
}
