/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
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

it('an address is read for who writes a background where that names it, and no other', () => {
  const [ours, light, another] = ['ours', 'light', 'another'].map((s) => `https://a.test/${s}.png`);
  const image = (url: string) => ({ name: 'image', params: { source: { name: 'url', params: url } } });
  const owner = new CanvasOwner(() => undefined);
  owner.show({ light: image(light) }, { light: { origin: 'file' } });
  const read = () => [ours, light, another].map((url) => owner.readerOf(url).origin);
  expect(owner.as({ origin: 'host' }, read, { variant: image(ours) })).toEqual(['host', 'file', 'file']);
  // an address that a file named too, as light
  expect(owner.as({ origin: 'host' }, read, { variant: image(light) })).toEqual(['host', 'host', 'file']);
});
