/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { until } from '@molstar/test-harness/wait';
import { describe, expect, it, vi } from 'vitest';
import { Quat, Vec3 } from '@molstar/core/math/linear-algebra';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { WebGPUContext } from '@molstar/graphics/gl/webgpu/context';
import { CustomProperties } from '@molstar/model/model/custom-property';
import type { ParticleList, ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { DefaultPluginSpec } from '@molstar/plugin/default-spec';
import { ParticlesRegistry } from '@molstar/plugin/particles-registry';
import { PluginStateTransform, PluginStateObject as SO } from '@molstar/plugin/state/objects';
import { ParticlesRepresentation3D } from '@molstar/plugin/state/transforms/particles/representation';
import { ParticleTileSetFromList, ParticleTilesView } from '@molstar/plugin/state/transforms/particles/tiles';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

// A page store's object drawn by the sphere raster, its list replaced in turn (a document opened after another): the
// object each replacement drops is disposed, so the raster releases its buffers; the buffers alive stay as many
// (particle-store.md §3, sphere-raster.md §2).

const Size = 48;
const Count = 16;

/** the sphere raster's buffers of one object (`ObjectKernels`), by label */
const ObjectBufferLabels = new Set([
  'sphere raster clip objects',
  'sphere raster blocks',
  'sphere raster block firsts',
  'sphere raster regions dispatch',
]);

/** 16 particles on a 4² grid, two targets of one sphere each, made anew each call (other `ParticleTarget`s) */
function createList(): ParticleList {
  const coordinates = new Float32Array(Count * 3);
  const rotations = new Float32Array(Count * 4);
  const targets = new Int32Array(Count);
  const q = Quat();
  for (let i = 0; i < Count; ++i) {
    coordinates.set([(i % 4) * 20, Math.floor(i / 4) * 20, 0], i * 3);
    targets[i] = i < Count / 2 ? 1 : 2;
    Quat.setAxisAngle(q, Vec3.create(0, 0, 1), i * 0.4);
    rotations.set([q[0], q[1], q[2], q[3]], i * 4);
  }
  const sphere = (r: number): ParticleTarget => ({
    kind: 'sites',
    sites: { count: 1, positions: new Float32Array(3), radii: Float32Array.of(r) },
  });
  return {
    label: 'grid',
    count: Count,
    targets,
    targetInfo: new Map([
      [1, { name: 'one' }],
      [2, { name: 'two' }],
    ]),
    targetMapping: new Map([
      [1, sphere(4)],
      [2, sphere(6)],
    ]),
    coordinates,
    rotations,
    getParticleLabel: (i) => `particle ${i}`,
    sourceData: { kind: 'test', name: 'test', data: {} },
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
  };
}

const ListOf = PluginStateTransform.BuiltIn({
  name: 'test-paged-reset-list-of',
  from: SO.Root,
  to: SO.Particle.List,
  params: { list: PD.Value<ParticleList>(undefined as any, { isHidden: true }) },
})({
  apply: ({ params }) => new SO.Particle.List(params.list, { label: 'grid' }),
});

// Medium: a new device compiling the culling and raster kernels, several seconds

describe.skipIf(!WebGPU.module)('a page store replaced on WebGPU', () => {
  it(
    "releases the sphere raster's buffers of the object each replacement drops",
    { tags: ['medium'] },
    async (ctx) => {
      const spec = DefaultPluginSpec();
      const plugin = await createWebGPUPlugin(
        { ...spec, registry: [...(spec.registry ?? []), ...ParticlesRegistry] },
        { width: Size, height: Size },
      );
      try {
        await plugin.init();
        const canvas = plugin.canvas3d!;
        const graphics = canvas.graphics as WebGPUContext;
        // shown skipped, not passed, where the device cannot run the raster
        if (!graphics.capabilities.atomicMinMax64) ctx.skip('no 64-bit atomics: no sphere raster');
        canvas.setProps({
          cameraFog: { name: 'off', params: {} },
          multiSample: { mode: 'off' } as never,
          postprocessing: { occlusion: { name: 'off', params: {} }, outline: { name: 'off', params: {} } },
          // every sphere of what it draws by the kernels: the object bound whatever its size on screen
          renderer: { ...canvas.props.renderer, sphereRaster: 'only' },
          marking: { enabled: false } as never,
          hiZ: { ...canvas.props.hiZ, enabled: false, gpu: false },
        });

        // the object buffers alive: made by the device, not destroyed since
        const alive = new Map<GPUBuffer, string>();
        const { device } = graphics;
        const createBuffer = device.createBuffer.bind(device);
        vi.spyOn(device, 'createBuffer').mockImplementation((descriptor) => {
          const buffer = createBuffer(descriptor);
          const label = descriptor.label ?? '';
          if (ObjectBufferLabels.has(label)) {
            alive.set(buffer, label);
            const destroy = buffer.destroy.bind(buffer);
            buffer.destroy = () => {
              alive.delete(buffer);
              destroy();
            };
          }
          return buffer;
        });

        let time = now();
        const frame = async () => {
          canvas.commit(true);
          canvas.camera.setState(canvas.camera.getFocus(Vec3.create(30, 30, 0), 60), 0);
          canvas.requestDraw();
          canvas.tick((time += 100) as now.Timestamp, { isSynchronous: true });
          await graphics.resources.pending.whenReady();
        };
        /** frames enough for a replaced object to be drawn and the dropped one's release to be prepared */
        const frames = async () => {
          for (let i = 0; i < 12; ++i) await frame();
        };

        const list = await plugin.build().toRoot().apply(ListOf, { list: createList() }).commit();
        const tiles = await plugin.build().to(list.ref).apply(ParticleTileSetFromList, { cells: 2 }).commit();
        const view = await plugin
          .build()
          .to(tiles.ref)
          .apply(ParticleTilesView, { tiles: { name: 'ids', params: { ids: '0-3' } }, frame: 0, slots: true })
          .commit();
        await plugin
          .build()
          .to(view.ref)
          .apply(ParticlesRepresentation3D, { type: { name: 'target', params: { lodPixelSize: 0 } } } as never)
          .commit();
        // the raster's kernels compiled in the background: drawn until it drew the store's object (its buffers made)
        await until(
          async () => {
            await frame();
            return alive.size >= ObjectBufferLabels.size;
          },
          { message: "the sphere raster never drew the store's object" },
        );
        await frames();
        const counts = [alive.size];

        for (let cycle = 0; cycle < 3; ++cycle) {
          await plugin
            .build()
            .to(list.ref)
            .update(ListOf, () => ({ list: createList() }))
            .commit();
          await frames();
          counts.push(alive.size);
        }
        // as many after each replacement as after the first draw (the parent: one object's set more each time)
        expect(counts, [...alive.values()].join(', ')).toEqual([counts[0], counts[0], counts[0], counts[0]]);
        expect(graphics.takeErrors?.() ?? []).toEqual([]);
      } finally {
        plugin.dispose();
      }
    },
    60_000,
  );
});
