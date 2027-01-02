/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { memoryBounds, memoryWorkers, workerHeapMB } from '../bounds.mjs';
import { guard, vitestSummary } from '../guard.mjs';

const GB = 1024 ** 3;

describe('the memory bounds by lane', () => {
  it('quick, medium and pr: the workers the memory affords and the heap limit', () => {
    for (const lane of ['quick', 'medium', 'pr']) {
      expect(memoryBounds(lane, 10, 16 * GB)).toEqual({
        maxWorkers: 5,
        execArgv: ['--max-old-space-size=1310'],
      });
    }
  });

  it('webgpu: the least heap limit, as its devices take the rest of the memory', () => {
    expect(memoryBounds('webgpu', 2, 7.8 * GB)).toEqual({ maxWorkers: 1, execArgv: ['--max-old-space-size=1024'] });
  });

  it('heavy and all (which runs the heavy tests): neither', () => {
    expect(memoryBounds('heavy', 10, 16 * GB)).toEqual({});
    expect(memoryBounds('all', 10, 16 * GB)).toEqual({});
  });

  it('the workers: at most the cores less one, at least one', () => {
    expect(memoryWorkers(4, 64 * GB)).toBe(3);
    expect(memoryWorkers(16, 64 * GB)).toBe(15);
    expect(memoryWorkers(10, 2 * GB)).toBe(1);
  });
});

describe("a worker's heap limit", () => {
  it('is its share of the memory: the one worker of a small machine, which loads every module, has the most', () => {
    expect(memoryBounds('quick', 2, 7.8 * GB)).toEqual({ maxWorkers: 1, execArgv: ['--max-old-space-size=2048'] });
    expect(workerHeapMB(3, 16 * GB)).toBe(2048);
    expect(workerHeapMB(5, 16 * GB)).toBe(1310);
    // never under what a worker of many holds
    expect(workerHeapMB(1, 2 * GB)).toBe(1024);
  });
});

const rec = (heap) => ({ pid: 1, file: 'a.test.ts', start: { heap: 10 }, end: { heap } });

describe('the heap guard', () => {
  it('passes under the bound, whatever Vitest said', () => {
    expect(guard([rec(100), rec(639)], 640)).toEqual({ over: [], failed: false, label: 'passed' });
  });

  it('fails on a file over the bound, and names how many', () => {
    const g = guard([rec(100), rec(700)], 640);
    expect(g.failed).toBe(true);
    expect(g.over).toHaveLength(1);
    expect(g.label).toBe('FAILED: 1 file(s) over');
  });

  it('fails when nothing was recorded (nothing was guarded)', () => {
    expect(guard([], 640)).toMatchObject({ failed: true, label: 'FAILED: no file recorded' });
  });
});

describe("Vitest's summary", () => {
  it('the failed files once each, then the totals, colors taken off', () => {
    const output = [
      ' ✓ |unit| a.test.ts (3 tests) 5ms',
      ' FAIL  |unit| b.test.ts > one > fails',
      ' FAIL  |unit| b.test.ts > two > fails',
      ' FAIL  |unit-dom| c.test.tsx > x',
      '\u001b[2m Test Files \u001b[22m 2 failed | 1 passed (3)',
      '      Tests  3 failed | 3 passed (6)',
      '   Duration  1.2s',
    ].join('\n');
    expect(vitestSummary(output)).toEqual([
      'FAIL  |unit| b.test.ts',
      'FAIL  |unit-dom| c.test.tsx',
      'Test Files  2 failed | 1 passed (3)',
      'Tests  3 failed | 3 passed (6)',
    ]);
  });
});
