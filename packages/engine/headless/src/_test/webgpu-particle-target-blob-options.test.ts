/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { getBlobShMaxDegree } from '@molstar/graphics/gl/compute/blob-surface';
import { describe, it } from 'vitest';
import { WebGPU } from './webgpu-module.js';
import { drawOverOptions, shortenWaits } from './particle-target-scene.js';

shortenWaits();

describe.skipIf(!WebGPU.module)("a particle target's blob surface over its options on WebGPU", () => {
  // in parts, a test each: a sweep whole is minutes on a software renderer (CI's), past a test's time there
  it.each([0, 1, 2, 3])(
    'draws every copy of blob surface targets over the range of their options, on the GPU where it can (part %i of 4)',
    { tags: ['medium'] },
    async (part) => {
      const method = (name: string, params: object) => ({ blobMethod: { name, params } });
      const sh = (degree: number, regularization: number) => ({
        blobShape: { name: 'sphericalHarmonics', params: { degree, regularization } },
      });
      const gpu = 'texture-mesh';
      await drawOverOptions('blob-surface', { blobSize: 12 }, (graphics) => {
        const maxDegree = getBlobShMaxDegree(graphics.compute!);
        return [
          { structure: { ...method('grid', {}), radiusOffset: 5, smoothness: 1 }, type: gpu },
          { structure: { ...method('emeans', { epochs: 10 }), smoothness: 3 }, type: gpu },
          { structure: { ...method('clustering', { iterations: 20 }), ...sh(0, 0.05) }, type: gpu },
          { structure: sh(maxDegree, 1), type: gpu },
          { structure: sh(maxDegree + 1, 0.05), type: 'mesh' },
          { structure: sh(4, 0), type: 'mesh' },
          { structure: { blobSize: 4 }, type: gpu },
          { structure: { blobSize: 200 }, type: gpu, coarse: true },
          { structure: { adjustResolution: false, resolution: 0.5 }, type: gpu },
          { structure: { quality: 'lowest' }, type: gpu, coarse: true },
          // the CPU's at the finest grid takes a software renderer minutes to draw
          { structure: { quality: 'highest' }, type: gpu, reference: { resolution: 0.5 } },
          { structure: { lodTolerance: 8 }, type: gpu },
        ].filter((_, i) => i % 4 === part);
      });
    },
    240_000,
  );
});
