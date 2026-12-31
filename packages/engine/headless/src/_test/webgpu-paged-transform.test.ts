/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { until } from '@molstar/test-harness/wait';
import { describe, expect, it, onTestFinished, vi } from 'vitest';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { WebGPUContext } from '@molstar/graphics/gl/webgpu/context';
import { CustomProperties } from '@molstar/model/model/custom-property';
import type { ParticleList, ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { ParticlesRegistry } from '@molstar/engine/particles-registry';
import { PluginStateTransform, PluginStateObject as SO } from '@molstar/engine/state/objects';
import { ParticlesRepresentation3D } from '@molstar/engine/state/transforms/particles/representation';
import { ParticleTileSetFromList, ParticleTilesView } from '@molstar/engine/state/transforms/particles/tiles';
import { watchRasterPixels } from './raster-pixels.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

// A page store's object placed by its representation's transform (particle-store.md §5): under a scale of 10 it draws
// as the same list with its positions and sizes scaled, by the sprites and by the sphere raster (culled where the
// transform puts it, else particles would be missing); under a scale below 1 with the raster drawing the small alone,
// a sphere small by its size as placed.

const Size = 64;
const Count = 16;
const Scale = 10;

/** 16 particles on a 4² grid 20 apart, two targets of one sphere each; positions and sizes times `scale` */
function createList(scale: number): ParticleList {
  const coordinates = new Float32Array(Count * 3);
  const targets = new Int32Array(Count);
  for (let i = 0; i < Count; ++i) {
    coordinates.set([(i % 4) * 20 * scale, Math.floor(i / 4) * 20 * scale, 0], i * 3);
    targets[i] = i < Count / 2 ? 1 : 2;
  }
  const sphere = (r: number): ParticleTarget => ({
    kind: 'sites',
    sites: { count: 1, positions: new Float32Array(3), radii: Float32Array.of(r * scale) },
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
      [1, sphere(8)],
      [2, sphere(9)],
    ]),
    coordinates,
    getParticleLabel: (i) => `particle ${i}`,
    sourceData: { kind: 'test', name: 'test', data: {} },
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
  };
}

const ListOf = PluginStateTransform.BuiltIn({
  name: 'test-paged-transform-list-of',
  from: SO.Root,
  to: SO.Particle.List,
  params: { list: PD.Value<ParticleList>(undefined as any, { isHidden: true }) },
})({
  apply: ({ params }) => new SO.Particle.List(params.list, { label: 'grid' }),
});

/** the values of `a` more than 2 off `b`'s (a software Vulkan's blending one off here and there) */
function differing(a: number[], b: number[]) {
  if (a.length !== b.length) return Math.max(a.length, b.length);
  let n = 0;
  for (let i = 0; i < a.length; ++i) if (Math.abs(a[i] - b[i]) > 2) n += 1;
  return n;
}

// Medium: a new device compiling the culling and raster kernels, several seconds

describe.skipIf(!WebGPU.module)('a page store under a transform on WebGPU', () => {
  it(
    'draws as the list scaled, by the sprites and the sphere raster',
    { tags: ['medium'] },
    async () => {
      const spec = DefaultPluginSpec();
      const plugin = await createWebGPUPlugin(
        { ...spec, registry: [...(spec.registry ?? []), ...ParticlesRegistry] },
        { width: Size, height: Size },
      );
      // Node has no `ImageData` (`readDrawingBuffer` returns one); the setup restores stubbed globals after the file
      if (typeof ImageData === 'undefined') {
        vi.stubGlobal(
          'ImageData',
          class {
            constructor(
              readonly data: Uint8ClampedArray,
              readonly width: number,
              readonly height: number,
            ) {}
          },
        );
      }
      try {
        await plugin.init();
        const canvas = plugin.canvas3d!;
        const graphics = canvas.graphics as WebGPUContext;
        const pixels = watchRasterPixels(graphics);
        onTestFinished(() => pixels.stop());
        const setRaster = (sphereRaster: 'off' | 'only' | 'on') =>
          canvas.setProps({
            cameraFog: { name: 'off', params: {} },
            multiSample: { mode: 'off' } as never,
            postprocessing: { occlusion: { name: 'off', params: {} }, outline: { name: 'off', params: {} } },
            // ('on': the spheres of 2.5 pixels as drawn all small, twice as large all large)
            renderer: { ...canvas.props.renderer, sphereRaster, sphereRasterRadius: 3 },
            marking: { enabled: false } as never,
            hiZ: { ...canvas.props.hiZ, enabled: false, gpu: false },
          });
        let time = now();
        let focusRadius = 420;
        /** the canvas' frame once its work settled (two alike), the camera on the scaled grid */
        const image = async () => {
          const { pending } = graphics.resources;
          let image: number[] = [];
          for (let i = 0; i < 12; ++i) {
            const tracked = pending.trackedCount;
            canvas.commit(true);
            canvas.camera.setState(canvas.camera.getFocus(Vec3.create(300, 300, 0), focusRadius), 0);
            canvas.requestDraw();
            canvas.tick((time += 100) as now.Timestamp, { isSynchronous: true });
            await graphics.waitForGpuCommandsComplete();
            await new Promise((r) => setImmediate(r));
            await pending.whenReady();
            const next = Array.from((await graphics.readDrawingBuffer()).data);
            const same = pending.trackedCount === tracked && next.every((v, k) => v === image[k]);
            image = next;
            if (same) break;
          }
          return image;
        };
        const modes: ['off' | 'only' | 'on', number][] = [['off', 10]];
        if (graphics.capabilities.atomicMinMax64) modes.push(['only', 10], ['on', 0.5]);
        for (const [mode, placement] of modes) {
          const scaled = Mat4.fromUniformScaling(Mat4(), placement);
          setRaster(mode);
          // with the split from farther off: the raster takes no sphere by the near plane
          focusRadius = mode === 'on' ? 1400 : 420;
          const background = await image();
          // the list with its positions and sizes scaled, drawn as it is (the raster's kernels compiled in the
          // background: drawn once they are)
          const list = await plugin
            .build()
            .toRoot()
            .apply(ListOf, { list: createList(Scale) })
            .commit();
          const tiles = await plugin.build().to(list.ref).apply(ParticleTileSetFromList, { cells: 2 }).commit();
          const view = await plugin
            .build()
            .to(tiles.ref)
            .apply(ParticleTilesView, { tiles: { name: 'ids', params: { ids: '0-3' } }, frame: 0, slots: true })
            .commit();
          const cell = await plugin
            .build()
            .to(view.ref)
            .apply(ParticlesRepresentation3D, { type: { name: 'target', params: { lodPixelSize: 0 } } } as never)
            .commit();
          const repr = cell.data!.repr;
          const reference = await until(
            async () => {
              const drawn = await image();
              return differing(drawn, background) > Size * 8 && drawn;
            },
            { message: `the scaled list never drawn (${mode})` },
          );
          if (mode !== 'off') expect(await pixels.count(), mode).toBeGreaterThan(100);

          // the list as it is placed by a scale (set before the list: kept by the store made again with it)
          repr.setState({ transform: scaled });
          await plugin
            .build()
            .to(list.ref)
            .update(ListOf, () => ({ list: createList(Scale / placement) }))
            .commit();
          canvas.update(repr);
          const placed = await image();
          if (mode !== 'off') expect(await pixels.count(), mode).toBeGreaterThan(100);
          // and not placed: a corner of the canvas, or past it
          repr.setState({ transform: Mat4.identity() });
          canvas.update(repr);
          const unplaced = await image();

          // as the scaled list draws it: a few edge texels apart at most
          expect(differing(placed, reference), mode).toBeLessThan(16);
          expect(differing(unplaced, reference), mode).toBeGreaterThan(Size * 8);
          await plugin.build().delete(list.ref).commit();
        }
        expect(graphics.takeErrors?.() ?? []).toEqual([]);
      } finally {
        plugin.dispose();
      }
    },
    60_000,
  );
});
