/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Sphere3D } from '@molstar/core/math/geometry';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { setTimingMode } from '@molstar/core/util/debug';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import { Viewport } from '@molstar/graphics/canvas3d/camera/util';
import { createFrame } from '@molstar/graphics/gl/renderable';
import { Renderer } from '@molstar/graphics/gl/renderer';
import { Scene } from '@molstar/graphics/gl/scene';
import type { WebGPUContext } from '@molstar/graphics/gl/webgpu/context';
import { ParticleTargetRepresentationParams } from '@molstar/graphics/repr/particles/representation/target/common';
import { createTargetPagedObject } from '@molstar/graphics/repr/particles/representation/target/paged';
import { Theme } from '@molstar/graphics/theme/theme';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { CustomProperties } from '@molstar/model/model/custom-property';
import { Particle, type ParticleList, type ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { ParticleSlots } from '@molstar/model/model/particles/particle-slots';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { ParticlesRegistry } from '@molstar/engine/particles-registry';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

// The parts of a page store's first update and first renderable on a large list, by their timing spans (`UserTiming`,
// timing mode): the store's pages and members, the renderable's sync and culler, the culler's first sync. A profile:
// the spans asserted present; their times read from a run.

const Size = 64;
const ParticleCount = 2_000_000;
const TargetCount = 50;
const PageCount = 8192;

/** `ParticleCount` particles in a 1000 Å cube, `TargetCount` targets of one sphere each, in pages of `PageCount` */
function createSlots(): ParticleList {
  const ids = Array.from({ length: TargetCount }, (_, i) => i + 1);
  const sphere = (r: number): ParticleTarget => ({
    kind: 'sites',
    sites: { count: 1, positions: new Float32Array(3), radii: Float32Array.of(r) },
  });
  const list: ParticleList = {
    label: 'cube',
    count: ParticleCount,
    targets: Int32Array.from({ length: ParticleCount }, (_, i) => 1 + (i % TargetCount)),
    targetInfo: new Map(ids.map((id) => [id, { name: `${id}` }])),
    targetMapping: new Map(ids.map((id) => [id, sphere(1 + (id % 4))])),
    coordinates: Float32Array.from({ length: ParticleCount * 3 }, (_, k) => (k * 7.31) % 1000),
    getParticleLabel: (i) => `particle ${i}`,
    sourceData: { kind: 'test', name: 'test', data: {} },
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
  };
  const pages = Math.ceil(ParticleCount / PageCount);
  return ParticleSlots.create(
    list,
    pages * PageCount,
    Array.from({ length: pages }, (_, k) => ({
      start: k * PageCount,
      list: Particle.subset(
        list,
        Int32Array.from({ length: Math.min(PageCount, ParticleCount - k * PageCount) }, (_, i) => k * PageCount + i),
      ),
    })),
    undefined,
    Sphere3D.create(Vec3.create(500, 500, 500), 870),
  );
}

/** the measures since `performance.clearMeasures`, summed by name */
function measures() {
  const by = new Map<string, number>();
  for (const e of performance.getEntriesByType('measure')) by.set(e.name, (by.get(e.name) ?? 0) + e.duration);
  return by;
}

// Heavy: two million particles, a new device compiling the culling kernels

describe.skipIf(!WebGPU.module)("a page store's first update and renderable on WebGPU", () => {
  it(
    'measures its parts: the pages, the members, the renderable, the first cull',
    { tags: ['heavy'] },
    async () => {
      const spec = DefaultPluginSpec();
      const plugin = await createWebGPUPlugin(
        { ...spec, registry: [...(spec.registry ?? []), ...ParticlesRegistry] },
        { width: Size, height: Size },
      );
      try {
        await plugin.init();
        const graphics = plugin.canvas3d!.graphics as WebGPUContext;
        const slots = createSlots();
        const paged = createTargetPagedObject(0, graphics);
        const props = PD.getDefaultValues(ParticleTargetRepresentationParams);
        const camera = new Camera();
        Viewport.set(camera.viewport, 0, 0, Size, Size);
        camera.setState({ ...camera.getFocus(Vec3.create(500, 500, 500), 900), radiusMax: 2000 }, 0);
        camera.update();
        const target = graphics.createRenderTarget(Size, Size, 'depth-stencil');
        const renderer = Renderer.create(graphics, { drawLists: false });
        const scene = Scene.create(graphics);

        performance.clearMeasures();
        setTimingMode(true);
        const times: Record<string, number> = {};
        try {
          let t = performance.now();
          // the store's update without a runtime asking to yield (its spans: one task)
          await paged.update({ runtime: SyncRuntimeContext }, slots, Theme.createEmpty(), props);
          times.update = performance.now() - t;
          t = performance.now();
          scene.add(paged.renderObjects[0]!);
          scene.commit();
          times.renderable = performance.now() - t;
          t = performance.now();
          renderer.setViewport(0, 0, Size, Size);
          renderer.update(camera, scene, createFrame());
          renderer.prepareCull(scene);
          times.firstCull = performance.now() - t;
          t = performance.now();
          await graphics.resources.preparePipelines(
            renderer.collect({ name: 'opaque' }, scene, graphics.describeTarget(target)),
          );
          times.pipelines = performance.now() - t;
          graphics.beginRenderPass(target);
          renderer.clear(true);
          renderer.renderOpaque(scene, camera);
          graphics.flush();
          await graphics.resources.pending.whenReady();
        } finally {
          setTimingMode(false);
        }
        const by = measures();
        const report = [...Object.entries(times), ...by].map(([k, v]) => `${k} ${v.toFixed(1)} ms`).join(', ');
        for (const span of ['store: pages', 'store: members', 'renderable: merged', 'renderable: sync']) {
          expect(by.has(span), `${span} missing: ${report}`).toBe(true);
        }
        expect(by.has('renderable: culler'), report).toBe(true);
        expect(graphics.takeErrors?.() ?? []).toEqual([]);
        renderer.dispose();
        scene.clear();
      } finally {
        plugin.dispose();
      }
    },
    300_000,
  );
});
