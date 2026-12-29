/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Canvas3DParams, migrateCanvas3DProps, normalizeCanvas3DProps } from '../canvas3d.js';

const occlusion = (params: object) => ({ postprocessing: { occlusion: { name: 'on', params } } });

describe('saved canvas props of renamed params', () => {
  it("occlusion's radii as exponents load as their lengths in Å, the other values kept", () => {
    const old = occlusion({
      samples: 16,
      radius: 8,
      bias: 1.2,
      multiScale: { name: 'on', params: { baseRadius: 3, spacing: 2, reach: 2 } },
    });
    const p = normalizeCanvas3DProps(undefined, old).postprocessing!.occlusion as any;
    expect(p.name).toBe('on');
    expect(p.params).toMatchObject({ samples: 16, distance: 256, bias: 1.2 });
    expect(p.params.multiScale.params).toEqual({ baseDistance: 8, spacing: 2, reach: 2 });
    expect('radius' in p.params).toBe(false);
    expect('baseRadius' in p.params.multiScale.params).toBe(false);
  });

  it("depth of field's `PPM` loads as `focusRange`, the same length", () => {
    const old = { postprocessing: { dof: { name: 'on', params: { blurReach: 0.01, inFocus: 3, PPM: 100 } } } };
    const p = normalizeCanvas3DProps(undefined, old).postprocessing!.dof as any;
    expect(p.params).toMatchObject({ blurReach: 0.01, inFocus: 3, focusRange: 100 });
    expect('PPM' in p.params).toBe(false);
  });

  it("illumination's `denoiseThreshold`, of colors, is not read as the light's `denoiseTolerance`: the default is", () => {
    const old = { illumination: { enabled: true, denoiseThreshold: [0.15, 1] } };
    const { illumination } = normalizeCanvas3DProps(undefined, old);
    expect(illumination).toEqual({ ...Canvas3DParams.illumination.defaultValue, enabled: true });
  });

  it('a new value wins over an old one; the props given are not changed; others pass through', () => {
    const both = occlusion({ radius: 8, distance: 10 });
    const migrated = migrateCanvas3DProps(both) as any;
    expect(migrated.postprocessing.occlusion.params.distance).toBe(10);

    const old = occlusion({ radius: 3 });
    const copy = JSON.parse(JSON.stringify(old));
    expect((migrateCanvas3DProps(old) as any).postprocessing.occlusion.params.distance).toBe(8);
    expect(old).toEqual(copy);

    const current = occlusion({ distance: 32 });
    expect(migrateCanvas3DProps(current)).toBe(current);
    expect(migrateCanvas3DProps(undefined)).toBeUndefined();
    expect(migrateCanvas3DProps(occlusion({ radius: 'x' }))).toEqual(occlusion({ radius: 'x' }));
  });
});
