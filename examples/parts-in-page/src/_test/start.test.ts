// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterEach, expect, it, vi } from 'vitest';
import { clearFontAtlasCache, setCanvasModule } from '@molstar/graphics/geo/geometry/text/font-atlas';
import { toMVS } from '@molstar/parts-extension';
import { start } from '../start.js';

// The example on its own page, with no graphics (jsdom has none): each step's picture, over one file read once.

const read = (path: string) => readFileSync(resolve(import.meta.dirname, path));

afterEach(() => {
  setCanvasModule(undefined as never);
  clearFontAtlasCache();
});

it('shows p53 on DNA, then the bases it reads, then what holds its zinc, then the angle; the file is read once', async () => {
  document.body.innerHTML = /<body[^>]*>([\s\S]*)<script/.exec(read('../index.html').toString())![1];
  vi.spyOn(console, 'warn').mockImplementation(() => {});
  const asked = vi.fn(async () => new Response(read('../../../../data/examples/1tup.bcif')));
  vi.stubGlobal('fetch', asked);
  // (nor has it a canvas to draw a label's letters on)
  const context = {
    measureText: () => ({ width: 8 }),
    clearRect() {},
    fillText() {},
    getImageData: (_x: number, _y: number, w: number, h: number) => ({ data: new Uint8ClampedArray(w * h * 4) }),
  };
  setCanvasModule({ createCanvas: () => ({ getContext: () => context }) } as never);
  const { view, go } = start();
  // the canvas is what jsdom cannot make: nothing else is wrong
  const Canvas = ['struct.view.create-failed'];
  expect((await view.ready).issues.map((i) => i.code)).toEqual(Canvas);
  const written = async () => JSON.stringify((await toMVS(view)).data);
  expect(await written()).not.toContain('measurement');

  expect((await go('letters')).issues.map((i) => i.code)).toEqual(Canvas);
  expect((await written()).match(/(?:D[AGCT]|LYS|ARG) \d+/g)).toEqual(['LYS 120', 'ARG 280']);

  expect((await go('zinc')).issues.map((i) => i.code)).toEqual(Canvas);
  expect((await written()).match(/"distance_measurement"/g)).toHaveLength(4);
  expect(await written()).toContain('HIS 179');
  document.querySelector<HTMLButtonElement>('#steps [value=shape]')!.click();
  expect(document.querySelector('[aria-pressed="true"]')?.textContent).toContain('tetrahedron');
  expect((await go('shape')).issues.map((i) => i.code)).toEqual(Canvas);
  expect((await written()).match(/"(?:distance|angle)_measurement"/g)).toEqual(['"angle_measurement"']);
  expect(asked).toHaveBeenCalledTimes(1);
  await view.dispose();
}, 60_000);
