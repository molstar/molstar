/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { Box3D } from '@molstar/core/math/geometry';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import {
  getVolumeServerBoxUrl,
  getVolumeServerCellUrl,
  getVolumeServerHeaderUrl,
  VolumeServerHeader,
} from '../volume-server.js';

const em = { serverUrl: 'https://maps.example.org', source: 'em', id: 'EMD-21375' };

describe('volume server URLs', () => {
  it('addresses the header of a map, its id in lower case', () => {
    expect(getVolumeServerHeaderUrl(em)).toBe('https://maps.example.org/em/emd-21375');
  });

  it('takes a server URL with a path and a slash at its end', () => {
    const entry = { serverUrl: 'https://example.org/densities/', source: 'x-ray', id: '1IEP' };
    expect(getVolumeServerHeaderUrl(entry)).toBe('https://example.org/densities/x-ray/1iep');
  });

  it('addresses the whole map', () => {
    expect(getVolumeServerCellUrl(em, 3)).toBe('https://maps.example.org/em/emd-21375/cell?detail=3');
  });

  it('addresses a box, its corners rounded to three digits', () => {
    const box = Box3D.create(Vec3.create(-1.23456, 0, -0.0001), Vec3.create(10, 20.5, 1 / 3));
    expect(getVolumeServerBoxUrl(em, box, 0)).toBe(
      'https://maps.example.org/em/emd-21375/box/-1.235,0,0/10,20.5,0.333?detail=0',
    );
  });
});

it('names every type a volume server packs values in', () => {
  expect(VolumeServerHeader.ValueType).toEqual({ Float32: 'float32', Int8: 'int8', Int16: 'int16', Uint16: 'uint16' });
});
