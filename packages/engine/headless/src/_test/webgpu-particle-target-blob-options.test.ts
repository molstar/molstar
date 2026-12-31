/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { getBlobShMaxDegree } from '@molstar/graphics/gl/compute/blob-surface';
import { afterAll, beforeAll, describe, it } from 'vitest';
import { WebGPU } from './webgpu-module.js';
import { createOptionsScene, type OptionsCase } from './particle-target-scene.js';

const method = (name: string, params: object) => ({ blobMethod: { name, params } });
const sh = (degree: number, regularization: number) => ({
  blobShape: { name: 'sphericalHarmonics', params: { degree, regularization } },
});
/** the largest degree the GPU takes */
const maxDegree = (graphics: GraphicsContext) => getBlobShMaxDegree(graphics.compute!);
const type = 'texture-mesh';
const Cases: OptionsCase[] = [
  { name: 'blobs of a grid', structure: { ...method('grid', {}), radiusOffset: 5, smoothness: 1 }, type },
  { name: 'blobs by means', structure: { ...method('emeans', { epochs: 10 }), smoothness: 3 }, type },
  { name: 'blobs by clustering', structure: { ...method('clustering', { iterations: 20 }), ...sh(0, 0.05) }, type },
  { name: "harmonics of the GPU's largest degree", structure: (g) => sh(maxDegree(g), 1), type },
  { name: 'harmonics past it, by the CPU', structure: (g) => sh(maxDegree(g) + 1, 0.05), type: 'mesh' },
  { name: 'harmonics not regularized, by the CPU', structure: sh(4, 0), type: 'mesh' },
  { name: 'small blobs', structure: { blobSize: 4 }, type },
  { name: 'one large blob', structure: { blobSize: 200 }, type, coarse: true },
  { name: 'a fine grid', structure: { adjustResolution: false, resolution: 0.5 }, type },
  { name: 'the lowest quality', structure: { quality: 'lowest' }, type, coarse: true },
  // the CPU's at the finest grid takes a software renderer minutes to draw
  { name: 'the highest quality', structure: { quality: 'highest' }, type, reference: { resolution: 0.5 } },
  { name: 'a large tolerance', structure: { lodTolerance: 8 }, type },
];

describe.skipIf(!WebGPU.module)('every copy of blob surface targets drawn, on the GPU where it can, on WebGPU', () => {
  let scene: Awaited<ReturnType<typeof createOptionsScene>>;
  beforeAll(async () => {
    scene = await createOptionsScene('blob-surface', { blobSize: 12 });
  }, 240_000);
  afterAll(() => scene?.close());

  it.each(Cases)('with $name', { tags: ['medium'], timeout: 240_000 }, (c) => scene.expectDrawn(c));
});
