/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { expect, it } from 'vitest';
import { CanvasOwner } from '../canvas-owner.js';

// Security › The canvas's images: an image nobody is known to have named is a file's, whoever's command happens to run.

it('an address of nobody known is never read as the run at hand', () => {
  for (const origin of ['person', 'host', 'url'] as const)
    expect(new CanvasOwner(() => ({ origin })).readerOf('https://a.test/bg.png'), origin).toEqual({ origin: 'file' });
  const open = { origin: 'file', allowedHosts: new Set(['a.test']) } as const;
  expect(new CanvasOwner(() => open).readerOf('https://a.test/bg.png')).toBe(open);
});
