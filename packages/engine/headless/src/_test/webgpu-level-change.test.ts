/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CustomProperties } from '@molstar/model/model/custom-property';
import type { ParticleList, ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { ParticleTargetRepresentationParams } from '@molstar/graphics/repr/particles/representation/target/common';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { ParticlesRegistry } from '@molstar/engine/particles-registry';
import { PluginStateTransform, PluginStateObject as SO } from '@molstar/engine/state/objects';
import { ParticlesRepresentation3D } from '@molstar/engine/state/transforms/particles/representation';
import { drawSettled, getLevelChange, getLumaChange } from './level-change.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

// The popping metric (`getLevelChange`): a sheet of sites drawn with levels of detail, the camera moved away from it
// over the levels' boundaries; a field of copies at one distance, whose levels change spread over the camera's distances.

const Size = 96;

const ListOf = PluginStateTransform.BuiltIn({
  name: 'test-level-change-list-of',
  from: SO.Root,
  to: SO.Particle.List,
  params: { list: PD.Value<ParticleList>(undefined as any, { isHidden: true }) },
})({
  apply: ({ params }) => new SO.Particle.List(params.list, { label: 'sheet' }),
});

/** one copy of a sheet of 128² sites of 3 Å, 4 Å apart (512 Å across) */
function createSheet(): ParticleList {
  const n = 128 * 128;
  const positions = new Float32Array(n * 3);
  for (let i = 0; i < n; ++i) positions.set([(i % 128) * 4, Math.floor(i / 128) * 4, 0], i * 3);
  const sheet: ParticleTarget = {
    kind: 'sites',
    sites: { count: n, positions, radii: new Float32Array(n).fill(3) },
  };
  return {
    label: 'sheet',
    count: 1,
    coordinates: Float32Array.of(0, 0, 0),
    targets: new Int32Array(1),
    targetInfo: new Map([[0, { name: 'sheet' }]]),
    targetMapping: new Map([[0, sheet]]),
    getParticleLabel: (i: number) => `particle ${i}`,
    sourceData: { kind: 'test', name: 'test', data: {} },
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
  } as ParticleList;
}

/**
 * a field of 48² copies of a cube of 4³ sites of 3 Å, 4 Å apart, the copies 24 Å apart (1,128 Å across), all at one
 * distance from a camera facing the field
 */
function createField(): ParticleList {
  const sites = 4 * 4 * 4;
  const positions = new Float32Array(sites * 3);
  for (let i = 0; i < sites; ++i)
    positions.set([(i % 4) * 4 - 6, (Math.floor(i / 4) % 4) * 4 - 6, Math.floor(i / 16) * 4 - 6], i * 3);
  const cube: ParticleTarget = {
    kind: 'sites',
    sites: { count: sites, positions, radii: new Float32Array(sites).fill(3) },
  };
  const n = 48 * 48;
  const coordinates = new Float32Array(n * 3);
  for (let i = 0; i < n; ++i) coordinates.set([(i % 48) * 24, Math.floor(i / 48) * 24, 0], i * 3);
  return {
    label: 'field',
    count: n,
    coordinates,
    targets: new Int32Array(n),
    targetInfo: new Map([[0, { name: 'cube' }]]),
    targetMapping: new Map([[0, cube]]),
    getParticleLabel: (i: number) => `particle ${i}`,
    sourceData: { kind: 'test', name: 'test', data: {} },
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
  } as ParticleList;
}

describe('getLumaChange', () => {
  it('is the mean luma difference in % of full scale and the share of pixels changed by more than 8/255', () => {
    const a = Float32Array.of(0, 0, 0, 0);
    const b = Float32Array.of(1, 0.02, 0, 0);
    const c = getLumaChange(a, b);
    expect(c.mean).toBeCloseTo(25.5, 5);
    expect(c.share).toBe(25);
    expect(getLumaChange(a, a)).toEqual({ mean: 0, share: 0 });
  });
});

type Canvas = NonNullable<Awaited<ReturnType<typeof createWebGPUPlugin>>['canvas3d']>;

/** a plugin on WebGPU with `list` drawn as targets with levels of detail by size on screen, for `run` */
async function withList(list: ParticleList, run: (canvas: Canvas) => Promise<void>) {
  const spec = DefaultPluginSpec();
  const plugin = await createWebGPUPlugin(
    { ...spec, registry: [...(spec.registry ?? []), ...ParticlesRegistry] },
    { width: Size, height: Size },
  );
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
    canvas.setProps({
      cameraFog: { name: 'off', params: {} },
      multiSample: { mode: 'off' } as never,
      postprocessing: { occlusion: { name: 'off', params: {} }, outline: { name: 'off', params: {} } },
      marking: { enabled: false } as never,
    });
    const data = await plugin.build().toRoot().apply(ListOf, { list }).commit();
    const structure = {
      ...PD.getDefaultValues(ParticleTargetRepresentationParams).structure,
      siteColor: { name: 'off', params: {} },
    };
    await plugin
      .build()
      .to(data.ref)
      .apply(ParticlesRepresentation3D, {
        type: { name: 'target', params: { lodPixelSize: 1, structure } },
        colorTheme: { name: 'particle-entity', params: {} },
      } as never)
      .commit();
    await run(canvas);
    await plugin.build().delete(data.ref).commit();
  } finally {
    plugin.dispose();
  }
}

const max = (cs: readonly { mean: number }[]) => Math.max(...cs.map((c) => c.mean));

/**
 * The pixels of `data` (RGBA) by the level the levels' debug tint shows (`RendererProps.debugLevels`: its hue from
 * red for level 0 to blue for level 5), of those saturated and bright enough to read a hue from
 */
function countLevelTints(data: Uint8Array | Uint8ClampedArray) {
  const counts = new Array<number>(6).fill(0);
  for (let k = 0; k < data.length; k += 4) {
    const r = data[k] / 255;
    const g = data[k + 1] / 255;
    const b = data[k + 2] / 255;
    const hi = Math.max(r, g, b);
    const lo = Math.min(r, g, b);
    if (hi < 0.15 || hi - lo < 0.5 * hi) continue;
    const d = hi - lo;
    let h = hi === r ? ((g - b) / d) % 6 : hi === g ? (b - r) / d + 2 : (r - g) / d + 4;
    h = (h < 0 ? h + 6 : h) / 6;
    // past blue (magenta, back to red) not a level's
    if (h > 0.75) continue;
    counts[Math.min(5, Math.round((h / (2 / 3)) * 5))]++;
  }
  return counts;
}

describe.skipIf(!WebGPU.module)('the levels of detail measured along a camera path on WebGPU', () => {
  it(
    'counts what the levels change from frame to frame, nothing where the levels are those of the frame drawn',
    { tags: ['medium'] },
    async () => {
      await withList(createSheet(), async (canvas) => {
        // the sheet's center from 150 Å to about 2,400 Å away, a factor of 1.5 a frame: across the levels' boundaries
        const center = Vec3.create(254, 254, 0);
        const frames = 8;
        const change = await getLevelChange(
          canvas,
          (i) => canvas.camera.setState(canvas.camera.getFocus(center, 150 * Math.pow(1.5, i)), 0),
          frames,
        );
        expect(change.levels.length).toBe(frames - 1);
        // with the sphere raster as set (not turned off to measure): freezing at the view drawn changes nothing beyond
        // what drawing a frame twice changes
        expect(canvas.props.renderer.sphereRaster).not.toBe('off');
        expect(max(change.controls)).toBeLessThanOrEqual(max(change.floors) + 0.01);
        // the levels change something along the path, above the floor
        expect(max(change.levels)).toBeGreaterThan(max(change.floors) + 0.1);
      });
    },
    120_000,
  );

  it(
    'spreads the copies at one distance over a range of distances as they change level',
    { tags: ['medium'] },
    async () => {
      await withList(createField(), async (canvas) => {
        // the field's center from 60 Å to about 540 Å away, a factor of 1.06 a frame: across two levels' boundaries
        const center = Vec3.create(564, 564, 0);
        const setView = (i: number) =>
          canvas.camera.setState(canvas.camera.getFocus(center, 60 * Math.pow(1.06, i)), 0);
        // a perspective view (the plugin's is orthographic, where a level is the view's pixel size's at every distance),
        // settled at the first view before the path
        canvas.setProps({ camera: { ...canvas.props.camera, mode: 'perspective' } });
        setView(0);
        await drawSettled(canvas);
        const frames = 40;
        const change = await getLevelChange(canvas, setView, frames);
        // the raster on, drawing (its spheres the field's far copies'): nothing without a change beyond a frame drawn twice
        expect(change.rasterResolves).toBeGreaterThan(0);
        const floor = max(change.floors);
        expect(max(change.controls)).toBeLessThanOrEqual(floor + 0.01);
        const total = change.levels.reduce((t, c) => t + c.mean, 0);
        const changed = change.levels.filter((c) => c.mean > floor + 0.1).length;
        // the copies at one distance change level over many frames (all at once: 3 of 39 frames, up to 14 % of luma),
        // no frame changing much of the whole (all at once: 40 %; spread: under 10 %)
        expect(changed).toBeGreaterThan(10);
        expect(max(change.levels)).toBeLessThan(0.2 * total);
      });
    },
    120_000,
  );

  it(
    'tints each level by its own hue with the levels debug option, none without',
    { tags: ['medium'] },
    async () => {
      await withList(createField(), async (canvas) => {
        const center = Vec3.create(564, 564, 0);
        canvas.setProps({ camera: { ...canvas.props.camera, mode: 'perspective' } });
        const read = async (debugLevels: boolean) => {
          canvas.setProps({ renderer: { ...canvas.props.renderer, debugLevels } });
          await drawSettled(canvas);
          const graphics = canvas.graphics as unknown as { readDrawingBuffer(): Promise<{ data: Uint8Array }> };
          return countLevelTints((await graphics.readDrawingBuffer()).data);
        };
        // the field from near (its copies at the finest level) to far (coarser ones), the levels' tints read at each
        const seen = new Set<number>();
        for (const distance of [60, 120, 240, 480]) {
          canvas.camera.setState(canvas.camera.getFocus(center, distance), 0);
          const tinted = await read(true);
          for (let l = 0; l < tinted.length; ++l) if (tinted[l] > 20) seen.add(l);
        }
        // the finest level red, a coarser one another hue
        expect(seen.has(0)).toBe(true);
        expect(seen.size).toBeGreaterThan(1);
        // without the option the theme's colors (an entity's: none of a level's tints as such)
        canvas.camera.setState(canvas.camera.getFocus(center, 60), 0);
        const on = await read(true);
        const off = await read(false);
        expect(on[0]).toBeGreaterThan(20);
        expect(off[0]).toBeLessThan(on[0] / 4);
      });
    },
    120_000,
  );
});
