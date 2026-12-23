/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { VisualBands } from '@molstar/graphics/repr/visual-bands';
import { getParticleLayerBands, type ParticleLayer } from '../particle-layers.js';

const layer = (type: string): ParticleLayer => ({ structure: { type } });

describe('getParticleLayerBands', () => {
  it('gives the hand-over its bands near to far, then the overlays theirs', () => {
    const near = layer('spacefill');
    const mid = layer('cartoon');
    const far = layer('gaussian-surface');
    const over = layer('blob-surface');
    const bands = getParticleLayerBands({
      handOver: { layers: [near, mid, far], boundaries: [60, 400], overlap: 20 },
      overlays: [{ layer: over }, { layer: over, lod: Vec3.create(100, 0, 50) }],
    });
    expect(bands.map((b) => b.layer)).toEqual([near, mid, far, over, over]);
    expect(bands.slice(0, 3).map((b) => b.lod)).toEqual(VisualBands.handOver([60, 400], 20));
    expect(bands[3].lod).toEqual(Vec3.create(0, 0, 0));
    expect(bands[4].lod).toEqual(Vec3.create(100, 0, 50));
    // every pixel of the hand-over by one layer
    expect(
      VisualBands.check(
        bands.slice(0, 3).map((b) => b.lod),
        0,
        1000,
      ),
    ).toEqual([]);
  });

  it('refuses a hand-over whose layers are not one more than its boundaries', () => {
    expect(() =>
      getParticleLayerBands({ handOver: { layers: [layer('spacefill')], boundaries: [60], overlap: 20 } }),
    ).toThrow();
  });
});
