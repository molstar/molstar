/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { CustomProperties } from '@molstar/model/model/custom-property';
import type { ParticleList, ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { SizeTheme } from '@molstar/graphics/theme/size';
import { ParticleTargetRepresentationProvider } from '../target/representation.js';

// The device changed under particle targets (a fallback from WebGPU, `setGraphics`): a target's visual is made by the
// device of now, not kept as the one before made it.

/** a site at the origin, as a target */
const site = (): ParticleTarget => ({
  kind: 'sites',
  sites: { count: 1, positions: new Float32Array([0, 0, 0]), radii: new Float32Array([1]) },
});

function particles(): ParticleList {
  return {
    count: 2,
    keys: new Int32Array([0, 1]),
    targets: new Int32Array([0, 0]),
    targetInfo: new Map([[0, {}]]),
    targetMapping: new Map([[0, site()]]),
    coordinates: new Float32Array([0, 0, 0, 10, 0, 0]),
    radii: new Float32Array([1, 1]),
    getParticleLabel: (index) => `${index}`,
    sourceData: { kind: 'test', name: 'test', data: {} },
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
  };
}

/** a device that draws sphere impostors (`fragDepth`), or not */
const graphics = (fragDepth: boolean) => ({ capabilities: { fragDepth } }) as never;

function create() {
  const provider = ParticleTargetRepresentationProvider;
  return provider.factory(
    { colorThemeRegistry: ColorTheme.createRegistry(), sizeThemeRegistry: SizeTheme.createRegistry() },
    provider.getParams,
  );
}

describe('particle targets, the device changed', () => {
  it('makes a target of what the device of now draws, on an update of nothing else', async () => {
    const list = particles();
    const repr = create();
    repr.setGraphics!(graphics(true));
    await repr.createOrUpdate({ gpuCulling: false }, list).run();
    expect(repr.renderObjects.map((o) => o.type)).toEqual(['spheres']);
    const before = repr.renderObjects[0];

    // the same device: kept
    await repr.createOrUpdate({ alpha: 0.9 }).run();
    expect(repr.renderObjects[0]).toBe(before);

    // one without impostors: the sites' mesh, made anew
    repr.setGraphics!(graphics(false));
    await repr.createOrUpdate({ alpha: 0.8 }).run();
    expect(repr.renderObjects.map((o) => o.type)).toEqual(['mesh']);
    repr.destroy();
  });
});
