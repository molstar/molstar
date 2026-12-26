/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { expect, it } from 'vitest';
import { directReads } from '../direct-reads.mjs';

const whats = (text, bare = false) => directReads('a.ts', text, bare).map((r) => r.what);

it('finds a read through a global object, and a beacon', () => {
  expect(
    whats("globalThis.fetch(u); window['fetch'](u); new globalThis.XMLHttpRequest(); navigator.sendBeacon(u);"),
  ).toEqual(['globalThis.fetch', 'window.fetch', 'globalThis.XMLHttpRequest', 'navigator.sendBeacon']);
  expect(whats('plugin.fetch(u); let f: typeof globalThis.fetch; fetch(u);')).toEqual([]);
});

it("finds the plain names where asked, but a file's own", () => {
  expect(whats('fetch(u); new Image();', true)).toEqual(['fetch', 'Image']);
  expect(whats('function fetch(u: string) {} fetch(u);', true)).toEqual([]);
});
