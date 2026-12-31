/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { StorageBuffer } from '@molstar/graphics/gl/compute';
import type { GraphicsContext } from '@molstar/graphics/gl/context';

/**
 * Tells a test that the sphere raster draws, and not the impostors, whose image is then compared with itself: they draw
 * until its kernels are compiled, and whatever it does not take. Its resolves (`stats.sphereRasterResolves`) alone don't
 * tell: they are drawn, and counted, where it wrote no pixel. Of renderers made until `stop`
 */
export function watchRasterPixels(graphics: GraphicsContext) {
  const compute = graphics.compute!;
  const { stats } = graphics;
  const { createBuffer } = compute;
  let last: StorageBuffer | undefined;
  let resolves = stats.sphereRasterResolves;
  compute.createBuffer = (byteLength, label) => {
    const buffer = createBuffer.call(compute, byteLength, label);
    if (label !== 'sphere raster visibility') return buffer;
    // cleared for each draw
    const { clear } = buffer;
    return Object.assign(buffer, {
      clear: (...args: Parameters<typeof clear>) => {
        last = buffer;
        clear(...args);
      },
    });
  };
  return {
    /** the pixels its last draw since the last `count` wrote; 0 where it drew none since, or none was resolved */
    count: async () => {
      const buffer = stats.sphereRasterResolves > resolves ? last : undefined;
      resolves = stats.sphereRasterResolves;
      last = undefined;
      if (!buffer || buffer.isDestroyed) return 0;
      // an id and a depth a pixel, 0 where none was written
      const words = new Uint32Array(await buffer.readAsync());
      let count = 0;
      for (let i = 1; i < words.length; i += 2) if (words[i] !== 0) count += 1;
      return count;
    },
    stop: () => {
      compute.createBuffer = createBuffer;
    },
  };
}
