/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @module-tag medium

import { afterAll, beforeAll, describe } from 'vitest';
import type { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { type Case, createTiledPlugin, on, testCases } from './image-tiles-cases.js';
import { WebGPU } from './webgpu-module.js';

/**
 * Illumination with long rays: past the tile the context's coarser cells tell where one is looked at, elsewhere than in
 * the whole frame: its noise is another, that of 512 rays a level or two. `share` of the pixels may be off by more
 * than 2
 */
const longRays = (share: number): Pick<Case, 'levels' | 'pixels' | 'line'> => ({
  levels: [2, "the light's noise"],
  pixels: [share, "the light's noise"],
  line: [20, "the light's noise, scattered"],
});

/** The cases at 2^`maxIterations` iterations, `share` of the pixels off by the noise of long rays at most */
const getCases = (maxIterations: number, share: number): Case[] => [
  {
    // the noise the frame's pixels', the quality the iteration's; its denoise within the overlap, its paths (their
    // reach bounded at the near plane) past the tile reading the frame's context's tracing input: short rays, most
    // within the tile (the lights' rays in a case of their own)
    name: 'illumination',
    illumination: { maxIterations, rayDistance: 4, shadowEnable: false },
    line: [6, "a ray's hit tested against the context's coarser input: a pixel's sample off, scattered"],
  },
  {
    // long rays (the default distance): many past the tile
    name: 'illumination, past the tile',
    illumination: { maxIterations, rayDistance: 256, shadowEnable: false },
    ...longRays(share),
  },
  {
    // the lights' rays as well
    name: 'illumination, shadows of the lights',
    illumination: { maxIterations, rayDistance: 256, shadowEnable: true },
    ...longRays(share),
  },
  {
    // bloom's coarser levels gathered by a first pass over the tiles, which traces one iteration (bloom reads the
    // tracing input's shading, not the traced light): however many follow
    name: 'illumination, bloom at its largest reach',
    postprocessing: on('bloom', { mode: 'luminosity', threshold: 0, reach: 0.25 }),
    illumination: { maxIterations: maxIterations - 1, rayDistance: 4 },
    line: [6, "a ray's hit tested against the context's coarser input: a pixel's sample off, scattered"],
    pixels: [
      0.0015,
      "the context's texels centered on every other frame pixel (as the depth levels' cells): a read 0 or 1 pixel off",
    ],
  },
];

describe.skipIf(!WebGPU.module)('a tiled image equals the whole frame, illuminated (WebGPU)', () => {
  let plugin: HeadlessPluginContext;
  beforeAll(async () => {
    plugin = await createTiledPlugin();
  }, 120_000);
  afterAll(() => {
    plugin?.canvas3d?.graphics.setPixelScale(1);
    plugin?.dispose();
  });

  // Pixels off, of 57,600: 7 with short rays, 281 with long ones; with none of the context's input, or none of its
  // cells, 94 and 1,747 or more (on a line 2 and 15, 9 and 49)
  testCases(() => plugin, getCases(3, 0.01));

  // an image's own quality, 32 iterations: less noise, so a closer bound (2 and 249, 90 and 1,622)
  describe('at full quality', { tags: ['heavy'] }, () => {
    testCases(() => plugin, getCases(5, 0.005));
  });
});
