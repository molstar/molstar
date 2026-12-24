/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, it } from 'vitest';
import { WebGPU } from './webgpu-module.js';
import { drawOverOptions, shortenWaits } from './particle-target-scene.js';

shortenWaits();

describe.skipIf(!WebGPU.module)("a particle target's molecular surface over its options on WebGPU", () => {
  // in parts, as the blob surface's (`webgpu-particle-target-blob-options.test.ts`)
  it.each([0, 1, 2])(
    'draws every copy of molecular surface targets over the range of their options, on the GPU (part %i of 3)',
    { tags: ['medium'] },
    async (part) => {
      const type = 'texture-mesh';
      const getCases = () =>
        [
          { structure: { probeRadius: 0 }, type },
          { structure: { probeRadius: 10 }, type },
          { structure: { resolution: 0.5 }, type },
          { structure: { resolution: 4 }, type, coarse: true },
          { structure: { quality: 'lowest' }, type, coarse: true },
          // the CPU's at 0.1 Å takes a software renderer minutes to draw
          { structure: { quality: 'highest' }, type, reference: { resolution: 0.5 } },
          { structure: { lodTolerance: 0 }, type },
          { structure: { lodTolerance: 8 }, type },
        ].filter((_, i) => i % 3 === part);
      await drawOverOptions('molecular-surface', {}, getCases, true);
    },
    240_000,
  );
});
