/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import type { RuntimeContext } from '@molstar/core/task';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CustomProperties } from '@molstar/model/model/custom-property';
import type { ParticleList, ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { Theme } from '@molstar/graphics/theme/theme';
import { ParticleTargetRepresentationParams } from '../target/common.js';
import { createTargetPagedObject } from '../target/paged.js';
import { createGl } from '../../../../gl/_test/gl.shim.js';
import { createContext } from '../../../../gl/webgl/context.js';

// The page store's first update yields between the members it makes: an update of many new targets is several tasks,
// each one member's (particle-store.md §2).

const TargetCount = 12;

const site = (): ParticleTarget => ({
  kind: 'sites',
  sites: { count: 1, positions: new Float32Array(3), radii: Float32Array.of(1) },
});

/** a list of a particle a target */
function createList(): ParticleList {
  const ids = Array.from({ length: TargetCount }, (_, i) => i + 1);
  return {
    label: 'list',
    count: TargetCount,
    targets: Int32Array.from(ids),
    targetInfo: new Map(ids.map((id) => [id, { name: `${id}` }])),
    targetMapping: new Map(ids.map((id) => [id, site()])),
    coordinates: Float32Array.from({ length: TargetCount * 3 }, (_, k) => k * 4),
    getParticleLabel: (i) => `particle ${i}`,
    sourceData: { kind: 'test', name: 'test', data: {} },
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
  };
}

/** a runtime that asks for every update, counting them */
function countingRuntime() {
  const runtime = {
    updates: 0,
    shouldUpdate: true,
    isSynchronous: false,
    update() {
      runtime.updates += 1;
    },
  };
  return runtime;
}

const props = PD.getDefaultValues(ParticleTargetRepresentationParams);
const theme = Theme.createEmpty();
const graphics = createContext(createGl(32, 32, {}));

describe("a page store's first update", () => {
  it('yields between the members it makes', async () => {
    const paged = createTargetPagedObject(0, graphics);
    const list = createList();
    const runtime = countingRuntime();
    await paged.update({ runtime: runtime as RuntimeContext }, list, theme, props);
    expect(paged.renderObject).toBeDefined();
    expect(runtime.updates).toBeGreaterThanOrEqual(TargetCount - 1);

    // the same targets again (a reset, its members kept): none made, no yield
    const again = countingRuntime();
    await paged.update({ runtime: again as RuntimeContext }, list, theme, props);
    expect(again.updates).toBe(0);
  });
});
