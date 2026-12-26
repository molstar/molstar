/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, expect, it, vi } from 'vitest';
import { PluginConfig, PluginConfigManager } from '../config.js';

afterEach(() => vi.restoreAllMocks());

it('an item that is not there warns, once, and is no key', () => {
  const warn = vi.spyOn(console, 'warn').mockImplementation(() => {});
  const gone = (PluginConfig.General as Record<string, never>).Gone;
  for (let i = 0; i < 2; i++) {
    const config = new PluginConfigManager([
      [gone, true],
      [gone, true],
      [PluginConfig.General.PixelScale, 2],
    ]);
    expect(config.get(PluginConfig.General.PixelScale)).toBe(2);
  }
  expect(warn).toHaveBeenCalledTimes(1);
  expect(String(warn.mock.calls[0][0])).toContain('migrating-from-v5');
});
