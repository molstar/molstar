/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { until } from '../wait.js';

afterEach(() => vi.useRealTimers());

describe('until', () => {
  it('resolves when a boolean condition turns true, an assertion stops throwing, an async one resolves', async () => {
    let n = 0;
    setTimeout(() => (n = 3), 5);
    await until(() => n === 3);
    let m = 0;
    setTimeout(() => (m = 1), 5);
    await until(() => expect(m).toBe(1));
    let k = 0;
    await until(async () => (await Promise.resolve(), ++k > 3));
    expect(k).toBe(4);
  });

  it('resolves with what the condition returned', async () => {
    let n = 0;
    expect(await until(() => (++n > 2 ? { n } : false))).toEqual({ n: 3 });
  });

  it('fails with the last error, or its message, when the budget runs out', async () => {
    await expect(until(() => expect(1).toBe(2), { timeout: 20 })).rejects.toThrow(/expected 1 to be 2/);
    await expect(until(() => false, { timeout: 20, message: 'never' })).rejects.toThrow('never');
  });

  it('is not held by fake timers', async () => {
    vi.useFakeTimers();
    let done = false;
    void Promise.resolve().then(() => (done = true));
    await until(() => done);
  });
});
