/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { ValueCell } from '@molstar/core/util/value-cell';
import { BaseGeometry } from '@molstar/graphics/geo/geometry/base';
import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';
import type { TextureMesh } from '@molstar/graphics/geo/geometry/texture-mesh/texture-mesh';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import {
  createTargetGeometry,
  destroyTargetGeometry,
  getTargetGeometryChoice,
} from '@molstar/graphics/repr/particles/representation/target/geometry';
import { createTargetMember } from '@molstar/graphics/repr/particles/representation/target/member';
import { type ParticleTargetProps } from '@molstar/graphics/repr/particles/representation/target/common';
import { ParticleTargetStructureParams } from '@molstar/graphics/repr/particles/representation/target/params';
import { createResidentSurfaceLevels } from '@molstar/graphics/repr/particles/representation/target/resident-levels';
import type { VisualContext } from '@molstar/graphics/repr/visual';
import { Theme } from '@molstar/graphics/theme/theme';
import type { ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

/** A target of 343 sites 5 Å apart, `at` along x */
function createSites(at = 0): ParticleTarget {
  const n = 7;
  const count = n ** 3;
  const positions = new Float32Array(count * 3);
  for (let i = 0; i < count; ++i) {
    for (let d = 0; d < 3; ++d) positions[i * 3 + d] = 5 * ((Math.floor(i / n ** d) % n) - 3) + (d === 0 ? at : 0);
  }
  const sites = { count, positions, radii: new Float32Array(count).fill(1.7) };
  return { kind: 'sites', sites, center: Vec3.create(at, 0, 0) } as ParticleTarget;
}

const getProps = (props: object) =>
  ({
    ...PD.getDefaultValues(BaseGeometry.Params),
    ...PD.getDefaultValues(ParticleTargetStructureParams),
    type: 'blob-surface',
    quality: 'custom',
    tryUseGpu: true,
    ...props,
  }) as unknown as ParticleTargetProps;

describe.skipIf(!WebGPU.module)("a particle target's blob surface made on WebGPU", () => {
  let plugin: Awaited<ReturnType<typeof createWebGPUPlugin>>;
  let graphics: GraphicsContext;
  let ctx: VisualContext;
  beforeAll(async () => {
    plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
    await plugin.init();
    graphics = plugin.canvas3d!.graphics as GraphicsContext;
    ctx = { graphics, runtime: SyncRuntimeContext } as unknown as VisualContext;
  });
  afterAll(() => plugin?.dispose());

  const theme = Theme.createEmpty();
  const choose = (target: ParticleTarget, props: object) => getTargetGeometryChoice(target, getProps(props), graphics);

  /** `target`'s geometry, the limit of the device's buffers `bytes` once it is started: told before to be within it */
  async function makeLimited(target: ParticleTarget, props: object, bytes: number) {
    const compute = graphics.compute! as { maxStorageBufferSize: number };
    const limit = compute.maxStorageBufferSize;
    // the vertex arena at the device's limit
    const before = await createTargetGeometry(ctx, createSites(), theme, getProps({ lodTolerance: 0 }), graphics);
    try {
      const made = createTargetGeometry(ctx, target, theme, getProps(props), graphics);
      compute.maxStorageBufferSize = bytes;
      return await made;
    } finally {
      compute.maxStorageBufferSize = limit;
      destroyTargetGeometry(before);
    }
  }

  const alone = { blobSize: 12, adjustResolution: false, lodTolerance: 0, resolution: 0.5 };
  const level = { ...alone, lodTolerance: 0.5, lodRange: [0, 1, 0], lodFinest: 0.5 };

  it("makes a level found past the GPU's limits as it is extracted at a coarser grid, on the GPU", async () => {
    const target = createSites();
    const made = (await makeLimited(target, level, 64 * 1024)) as TextureMesh;
    expect(made.kind).toBe('texture-mesh');
    await made.arena.extracted;
    expect(made.arena.incomplete).toBe(false);
    expect(made.arena.readCount).toBeGreaterThan(0);
    // its other levels the GPU's still
    expect(choose(target, level)).toBe('blob-surface-gpu');
    destroyTargetGeometry(made);
  });

  it('makes a surface found past them by the CPU, from then on, at its grid alone', async () => {
    const target = createSites();
    const made = await makeLimited(target, alone, 64 * 1024);
    expect(made.kind).toBe('mesh');
    expect(choose(target, alone)).toBe('blob-surface');
    expect(choose(target, { ...alone, resolution: 2 })).toBe('blob-surface-gpu');
    expect(choose(target, level)).toBe('blob-surface-gpu');
    expect(choose(createSites(), alone)).toBe('blob-surface-gpu');
    // a level past them at every grid: the CPU's, its others too
    const unfit = await makeLimited(target, level, 1024);
    expect(unfit.kind).toBe('mesh');
    expect(choose(target, level)).toBe('blob-surface');
  });

  it('draws the targets an update has not come to by their octahedra once the levels are others', async () => {
    let written = 0;
    const residents = createResidentSurfaceLevels({
      getGraphics: () => graphics,
      getTheme: () => theme,
      materialId: 0,
      written: () => void (written += 1),
      told: () => {},
      run: (turn) => turn(SyncRuntimeContext),
      getMemory: () => 0,
      isLive: () => true,
    });
    const members: Awaited<ReturnType<typeof createTargetMember>>[] = [];
    try {
      const targets = [createSites(), createSites(100)];
      const props = getProps({ lodTolerance: 0.5, resolution: 1 });
      for (let id = 0; id < 2; ++id) {
        const member = await createTargetMember(
          ctx,
          targets[id],
          theme,
          residents.add(id, targets[id], props)!,
          graphics,
          0,
        );
        members.push(member);
        residents.setObject(id, member.renderObject);
      }
      residents.tell([0, 1], [0, 0]);
      await residents.whenMade();
      const getBases = (id: number) => {
        const { lodLevels } = members[id].renderObject.values as unknown as { lodLevels: ValueCell<LodLevelsValue> };
        return lodLevels.ref.value.isoBases!;
      };
      expect(new Set(getBases(1)).size).toBeGreaterThan(1);
      // larger blobs, fewer grids: the surfaces of both let go as the first is given
      const before = getBases(1);
      const { length } = before;
      written = 0;
      residents.add(0, targets[0], getProps({ lodTolerance: 0.5, resolution: 1, blobSize: 100 }));
      expect(getBases(1)).toEqual(before.map(() => before[length - 1]));
      await Promise.resolve();
      expect(written).toBeGreaterThan(0);
    } finally {
      residents.dispose();
      for (const member of members) destroyTargetGeometry(member.geometry);
    }
  });
});
