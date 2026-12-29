/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { ParticlesRegistry } from '@molstar/engine/particles-registry';
import { PagedShareCounts } from '@molstar/graphics/gl/renderable/merged-paged-culler';
import { VisualBands } from '@molstar/graphics/repr/visual-bands';
import { ParticlePackProvider } from '@molstar/engine/state/formats/particles/pack';
import { type ParticleLayer, setParticleLayers } from '@molstar/engine/state/helpers/particle-layers';
import { writeParticlePack } from '@molstar/model/formats/particles/pack';
import { Particle, type ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { createMolecule } from './target-sheet.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const Size = 128;

/** the molecule with a trace this far above the one without, never in one view close up */
const ChainY = 60;
/**
 * a molecule without a trace (a stand-in in a cartoon's layer), a carbon and an oxygen 1.4 Å apart in x at the origin,
 * and a chain with one (its cartoon) above it
 */
const createList = () =>
  Particle.create({
    label: 'molecules',
    coordinates: Float32Array.of(0, 0, 0, 0, ChainY, 0),
    targets: Int32Array.of(0, 1),
    entities: Int32Array.of(0, 1),
    entityInfo: new Map([0, 1].map((k) => [k, { name: `${k}` }])),
    targetMapping: new Map<number, ParticleTarget>([
      [
        0,
        {
          kind: 'sites',
          sites: {
            count: 2,
            positions: Float32Array.of(-0.7, 0, 0, 0.7, 0, 0),
            radii: Float32Array.of(1.7, 1.52),
            elements: Uint8Array.of(6, 8),
          },
        } as ParticleTarget,
      ],
      [1, createMolecule(0, 24)],
    ]),
  } as never);

const Fov = Math.PI / 4;
const Overlap = 0.4;
/** The Å a pixel covers at `distance` */
const pixel = (distance: number) => VisualBands.toScreen(distance, Fov, Size);

/** where the layers switch (Å from the camera): ball & stick up to the first, a cartoon to the second */
const [Sticks, Cartoon] = [16, 40];

/** a color a layer: a pixel tells which drew it */
const layer = (type: string, value: number, structure: object = {}): ParticleLayer => ({
  structure: { type, siteColor: { name: 'off', params: {} }, ...structure },
  params: { ignoreLight: true, lodFadeBy: 'fragment' },
  colorTheme: { name: 'uniform', params: { value } },
});

describe.runIf(!!WebGPU.module).each(['auto', 'on'] as const)(
  "a molecule without a trace in a cartoon's layers, page store %s (WebGPU)",
  (pageStore) => {
    let plugin: Awaited<ReturnType<typeof createWebGPUPlugin>>;
    let list = '';
    const errors: string[] = [];

    beforeAll(async () => {
      const spec = DefaultPluginSpec();
      plugin = await createWebGPUPlugin(
        { ...spec, registry: [...(spec.registry ?? []), ...ParticlesRegistry] },
        { width: Size, height: Size },
      );
      await plugin.init();
      const { device } = plugin.canvas3d!.graphics as unknown as { device?: GPUDevice };
      device?.addEventListener('uncapturederror', (e) => errors.push((e as GPUUncapturedErrorEvent).error.message));
      plugin.canvas3d!.setProps({
        camera: { mode: 'perspective', manualReset: true } as never,
        cameraFog: { name: 'off', params: {} },
        cameraClipping: { ...plugin.canvas3d!.props.cameraClipping, far: false, minNear: 0.1 },
        multiSample: { mode: 'off' } as never,
        postprocessing: {
          occlusion: { name: 'off', params: {} },
          outline: { name: 'off', params: {} },
          antialiasing: { name: 'off', params: {} },
        } as never,
      });
      const data = await plugin.builders.data.rawData({ data: writeParticlePack(createList()), label: 'pack' });
      list = (await ParticlePackProvider.parse(plugin, data)).list.ref;
      await setLayers({});
    });
    afterAll(() => plugin?.dispose());

    /** a cartoon (red) that stays on under ball & stick (green), a surface (blue) from afar */
    const setLayers = (cartoon: object) =>
      setParticleLayers(plugin, list, {
        handOver: {
          layers: [layer('cartoon', 0xff0000, { fallbackSize: 0.7, ...cartoon }), layer('gaussian-surface', 0x0000ff)],
          boundaries: [pixel(Cartoon)],
          overlap: Overlap,
          unit: 'screen',
        },
        overlays: [
          {
            layer: layer('ball-and-stick', 0x00ff00),
            lod: VisualBands.handOverScreen([pixel(Sticks)], Overlap)[0],
            unit: 'screen',
          },
        ],
        pageStore,
      });

    /** the pixels of each layer from `distance`, and those a layer leaves open among them */
    async function count(distance: number, y = 0) {
      const canvas = plugin.canvas3d!;
      canvas.camera.setState({
        target: Vec3.create(0, y, 0),
        position: Vec3.create(0, y, distance),
        up: Vec3.create(0, 1, 0),
        fov: Fov,
        radius: 3,
        radiusMax: 3,
      });
      let time = performance.now();
      let pixels = new Uint8Array(0) as ArrayLike<number>;
      for (let k = 0; k < 8; ++k) {
        canvas.commit(true);
        canvas.requestDraw();
        canvas.tick((time += 1000) as never, { isSynchronous: true });
        await canvas.graphics.resources.pending.whenReady();
        await new Promise((resolve) => setTimeout(resolve, 60));
        pixels = (await plugin.getImageRaw({ width: Size, height: Size })).data;
      }
      const out = { cartoon: 0, sticks: 0, surface: 0 };
      for (let o = 0; o < pixels.length; o += 4) {
        const [r, g, b] = [pixels[o], pixels[o + 1], pixels[o + 2]];
        if (r > g + 60 && r > b + 60) out.cartoon++;
        else if (g > r + 60 && g > b + 60) out.sticks++;
        else if (b > r + 60 && b > g + 60) out.surface++;
      }
      return out;
    }

    it('shows its spheres from the surface to ball & stick, not around its sticks', async () => {
      const { culled } = PagedShareCounts;
      const far = await count(Cartoon * 1.5);
      expect(far.surface).toBeGreaterThan(10);
      expect(far).toMatchObject({ cartoon: 0, sticks: 0 });

      const mid = await count(25);
      expect(mid.cartoon).toBeGreaterThan(100);
      expect(mid).toMatchObject({ sticks: 0, surface: 0 });

      const near = await count(10);
      expect(near.sticks).toBeGreaterThan(100);
      expect(near).toMatchObject({ cartoon: 0, surface: 0 });
      expect(PagedShareCounts.culled > culled).toBe(pageStore === 'on');
      expect(errors).toEqual([]);
    });

    it('hands over to ball & stick pixel by pixel, both in part in between', async () => {
      const at = await count(Sticks);
      expect(at.sticks).toBeGreaterThan(20);
      expect(at.cartoon).toBeGreaterThan(20);
    });

    it('leaves the cartoon of a molecule with a trace on, close up too', async () => {
      for (const distance of [12, 25]) {
        const at = await count(distance, ChainY);
        expect(at.cartoon, `${distance} Å`).toBeGreaterThan(100);
        expect(at.sticks > 20, `${distance} Å`).toBe(distance < Sticks);
      }
    });

    it('culls a view once a layer, its stand-ins with it', async () => {
      await count(12, ChainY / 2);
      const { culled } = PagedShareCounts;
      const canvas = plugin.canvas3d!;
      canvas.camera.setState({ position: Vec3.create(0, ChainY / 2, 13) });
      canvas.requestDraw();
      canvas.tick((performance.now() + 1e6) as never, { isSynchronous: true });
      expect(PagedShareCounts.culled - culled).toBe(pageStore === 'on' ? 3 : 0);
    });

    it('hides the sticks where the range is asked to be the whole layer', async () => {
      // without the rule: the spheres stay on with the cartoon
      await setLayers({ fallbackLod: VisualBands.handOverScreen([pixel(Cartoon)], Overlap)[0] });
      const near = await count(10);
      expect(near.cartoon).toBeGreaterThan(100);
      expect(near.sticks).toBe(0);
      await setLayers({});
      expect((await count(10)).cartoon).toBe(0);
    });
  },
);
