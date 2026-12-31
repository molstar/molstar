/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, it } from 'vitest';
import { WebGPU } from './webgpu-module.js';
import { createOptionsScene, type OptionsCase } from './particle-target-scene.js';

const type = 'texture-mesh';
const Cases: OptionsCase[] = [
  { name: 'no probe', structure: { probeRadius: 0 }, type },
  { name: 'a large probe', structure: { probeRadius: 10 }, type },
  { name: 'a fine grid', structure: { resolution: 0.5 }, type },
  { name: 'a coarse grid', structure: { resolution: 4 }, type, coarse: true },
  { name: 'the lowest quality', structure: { quality: 'lowest' }, type, coarse: true },
  // the CPU's at 0.1 Å takes a software renderer minutes to draw
  { name: 'the highest quality', structure: { quality: 'highest' }, type, reference: { resolution: 0.5 } },
  { name: 'no levels of detail', structure: { lodTolerance: 0 }, type },
  { name: 'a large tolerance', structure: { lodTolerance: 8 }, type },
];

describe.skipIf(!WebGPU.module)('every copy of molecular surface targets drawn, on the GPU, on WebGPU', () => {
  let scene: Awaited<ReturnType<typeof createOptionsScene>>;
  beforeAll(async () => {
    scene = await createOptionsScene('molecular-surface', {}, true);
  }, 240_000);
  afterAll(() => scene?.close());

  it.each(Cases)('with $name', { tags: ['medium'], timeout: 240_000 }, (c) => scene.expectDrawn(c));
});
