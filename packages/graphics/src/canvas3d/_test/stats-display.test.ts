/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { formatStats } from '../helper/stats-display.js';

const MiB = 1024 * 1024;
const NoBytes = {
  texture: 0,
  cubeTexture: 0,
  attribute: 0,
  elements: 0,
  pixelPack: 0,
  uniform: 0,
  renderbuffer: 0,
  storageBuffer: 0,
};

describe('stats display', () => {
  it("reads the frames' rate, the time between them and on the CPU: the mean and the longest", () => {
    const frames = { count: 4, cpuSum: 8, cpuMax: 3.5, intervalSum: 50, intervalMax: 20, intervalCount: 3 };
    const lines = formatStats(frames, NoBytes, undefined);
    expect(lines[0]).toBe('60 fps  16.7 ms (max 20.0)');
    expect(lines[1]).toBe('cpu 2.00 ms (max 3.50)');
  });

  it('reads no rate of one frame, nor of none', () => {
    const one = { count: 1, cpuSum: 120, cpuMax: 120, intervalSum: 0, intervalMax: 0, intervalCount: 0 };
    expect(formatStats(one, NoBytes, undefined).slice(0, 2)).toEqual(['- fps', 'cpu 120 ms (max 120)']);
    const none = { count: 0, cpuSum: 0, cpuMax: 0, intervalSum: 0, intervalMax: 0, intervalCount: 0 };
    expect(formatStats(none, NoBytes, undefined).slice(0, 2)).toEqual(['- fps', 'cpu - ms']);
  });

  it("reads the GPU resources' bytes by kind, and the heap's where told", () => {
    const frames = { count: 0, cpuSum: 0, cpuMax: 0, intervalSum: 0, intervalMax: 0, intervalCount: 0 };
    const bytes = {
      ...NoBytes,
      attribute: 900 * MiB,
      elements: 100 * MiB,
      texture: 40 * MiB,
      renderbuffer: 10 * MiB,
      storageBuffer: 2.5 * MiB,
    };
    expect(formatStats(frames, bytes, undefined).slice(2)).toEqual(['gpu 1053 MiB', '  geo 1000  tex 50.0  other 2.5']);
    expect(formatStats(frames, bytes, 512 * MiB)[4]).toBe('js heap 512 MiB');
  });
});
