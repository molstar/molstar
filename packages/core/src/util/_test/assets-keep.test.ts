/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, expect, it, vi } from 'vitest';
import { Asset, DefaultAssetManager } from '../assets.js';

// Bytes kept past their last holder (core › util › assets.md §6).

afterEach(() => vi.unstubAllGlobals());

it('are held again without a read, under another id, as long as somebody takes them', async () => {
  const fetch = vi.fn(async () => new Response('one'));
  vi.stubGlobal('fetch', fetch);
  const manager = new DefaultAssetManager();
  const url = 'https://a.test/x';
  const asset = Asset.getUrlAsset(manager, url);
  const first = await manager.resolve(asset, 'string').run();
  const kept = manager.keep(asset)!;
  expect([kept.size, kept.isHeld, manager.keep(asset) === kept]).toEqual([3, true, true]);
  first.dispose();
  expect([kept.isHeld, manager.has(asset)]).toEqual([false, false]);
  // nobody's read is answered by it on its own
  const other = Asset.getUrlAsset(manager, url);
  const drop = kept.holdAs(other);
  const again = await manager.resolve(other, 'string').run();
  drop();
  expect([again.data, kept.isHeld, manager.keep(other) === kept, fetch.mock.calls.length]).toEqual([
    'one',
    true,
    true,
    1,
  ]);
  again.dispose();
  expect(kept.isHeld).toBe(false);
  kept.holdAs(other)();
  expect(manager.has(other)).toBe(false);
  const anew = await manager.resolve(Asset.getUrlAsset(manager, url), 'string').run();
  expect(fetch).toHaveBeenCalledTimes(2);
  anew.dispose();
});
