/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { readFileSync } from 'node:fs';
import { describe, expect, it, vi } from 'vitest';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ClipGhostParams } from '@molstar/graphics/canvas3d/passes/clip-ghost';
import type { WebGPUContext } from '@molstar/graphics/gl/webgpu/context';
import { CustomProperties } from '@molstar/model/model/custom-property';
import type { ParticleList } from '@molstar/model/model/particles/particle-list';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { ParticlesRegistry } from '@molstar/engine/particles-registry';
import { PluginStateObject as SO, PluginStateTransform } from '@molstar/engine/state/objects';
import { ParticlesRepresentation3D } from '@molstar/engine/state/transforms/particles/representation';

import { WebGPU } from './webgpu-module.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';

// The clip ghosts (`Renderer.renderClipGhost`) of surface targets culled on the GPU, off the page store and on it, as
// those culled on the CPU: near of the surface, far off of its octahedron (`getGhostLevels`)

const Size = 256;
const Spacing = 36;
const Middle = Vec3.create(Spacing, Spacing, 0);

const ListOf = PluginStateTransform.BuiltIn({
  name: 'test-surface-ghosts-list',
  from: SO.Root,
  to: SO.Particle.List,
  params: { list: PD.Value<ParticleList>(undefined as any, { isHidden: true }) },
})({
  apply: ({ params }) => new SO.Particle.List(params.list, { label: 'grid' }),
});

/** 3 by 3 copies of crambin, the upper row cut away whole by a tilted plane */
async function createScene() {
  const spec = DefaultPluginSpec();
  const plugin = await createWebGPUPlugin(
    { ...spec, registry: [...(spec.registry ?? []), ...ParticlesRegistry] },
    { width: Size, height: Size },
  );
  if (typeof ImageData === 'undefined') {
    const Image = class {
      constructor(
        readonly data: Uint8ClampedArray,
        readonly width: number,
        readonly height: number,
      ) {}
    };
    vi.stubGlobal('ImageData', Image);
  }
  await plugin.init();
  const canvas = plugin.canvas3d!;
  canvas.setProps({
    camera: { ...canvas.props.camera, mode: 'perspective' },
    cameraFog: { name: 'off', params: {} },
    multiSample: { ...canvas.props.multiSample, mode: 'off' },
    marking: { ...canvas.props.marking, enabled: false },
    clipGhost: { name: 'on', params: { ...PD.getDefaultValues(ClipGhostParams), alpha: 1 } },
  });
  const file = readFileSync(new URL('../../../../../data/examples/1crn.cif', import.meta.url)).toString();
  const { builders } = plugin;
  const trajectory = await builders.structure.parseTrajectory(await builders.data.rawData({ data: file }), 'mmcif');
  const model = await builders.structure.createModel(trajectory);
  const structure = (await builders.structure.createStructure(model)).cell!.obj!.data;
  const list: ParticleList = {
    label: 'grid',
    count: 9,
    targets: Int32Array.from({ length: 9 }, (_, i) => 1 + (i % 2)),
    targetInfo: new Map(),
    targetMapping: new Map([
      [1, { kind: 'structure', structure }],
      [2, { kind: 'structure', structure }],
    ]),
    coordinates: Float32Array.from(
      { length: 27 },
      (_, k) => [Math.floor(k / 3) % 3, Math.floor(k / 9), 0][k % 3] * Spacing,
    ),
    getParticleLabel: (i) => `particle ${i}`,
    sourceData: { kind: 'test', name: 'test', data: {} },
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
  };
  const source = await plugin.build().toRoot().apply(ListOf, { list }).commit();
  const plane = {
    type: 'plane' as const,
    invert: false,
    position: Middle,
    rotation: { axis: Vec3.create(0, 0, 1), angle: 20 },
    scale: Vec3.create(1, 1, 1),
    transform: Mat4.identity(),
  };
  const graphics = canvas.graphics as WebGPUContext;
  let time = now();
  /** whether each pixel of the copies cut away whole (the image's upper part) is drawn, by `structureProps` and `props` */
  const ghosts = async (structureProps: object, props: object) => {
    const params = {
      structure: { quality: 'medium', lodTolerance: 4, ...structureProps },
      clip: { variant: 'pixel', objects: [plane] },
      ...props,
    };
    const type = { name: 'target', params };
    const repr = await plugin
      .build()
      .to(source.ref)
      .apply(ParticlesRepresentation3D, { type, colorTheme: { name: 'uniform', params: {} } } as never)
      .commit();
    canvas.commit(true);
    let image: ArrayLike<number> = [];
    // till the levels the view wants are made and read back
    for (let i = 0; i < 30; ++i) {
      canvas.camera.setState(canvas.camera.getFocus(Middle, 60), 0);
      canvas.requestDraw();
      canvas.tick((time += 100) as now.Timestamp, { isSynchronous: true });
      await graphics.waitForGpuCommandsComplete();
      await new Promise((resolve) => setTimeout(resolve, 20));
      await graphics.resources.pending.whenReady();
    }
    image = (await graphics.readDrawingBuffer()).data;
    await plugin.build().delete(repr.ref).commit();
    return Array.from({ length: Size * 100 }, (_, i) => image[i * 4] !== image[0]);
  };
  return { ghosts, dispose: () => plugin.dispose() };
}

const countOf = (pixels: boolean[]) => pixels.filter((p) => p).length;
const countDiffer = (a: boolean[], b: boolean[]) => a.filter((p, i) => p !== b[i]).length;
/** the pixels drawn of each copy of the upper row */
const countByCopy = (pixels: boolean[]) =>
  [
    [45, 102],
    [102, 158],
    [158, 220],
  ].map(([from, to]) => countOf(pixels.filter((_, i) => i % Size >= from && i % Size < to)));

describe.skipIf(!WebGPU.module)('clip ghosts of surface targets', () => {
  for (const tryUseGpu of [true, false]) {
    it(`are, culled on the GPU, those culled on the CPU (surfaces made on the ${tryUseGpu ? 'GPU' : 'CPU'})`, {
      tags: ['medium'],
      timeout: 120_000,
    }, async () => {
      const scene = await createScene();
      try {
        const surface = { type: 'gaussian-surface', tryUseGpu };
        const culls = [{ gpuCulling: true }, { pageStore: 'on' }];
        // near: of the surface; the copies about 22 pixels in radius, so past their far start at 64
        const near = await scene.ghosts({ ...surface, lodFarPixels: 1 }, { gpuCulling: false });
        const atFar = { ...surface, lodFarPixels: 64 };
        const far = await scene.ghosts(atFar, { gpuCulling: false });
        expect(Math.min(...countByCopy(near), ...countByCopy(far))).toBeGreaterThan(300);
        const apart = countDiffer(near, far);
        expect(apart).toBeGreaterThan(400);
        for (const cull of culls) {
          const label = JSON.stringify(cull);
          const nearDiffer = countDiffer(await scene.ghosts({ ...surface, lodFarPixels: 1 }, cull), near);
          expect(nearDiffer, label).toBeLessThan(apart / 8);
          // as the octahedra drawn where nothing is cut away (the store's are of another size), but for their outlines
          const whole = await scene.ghosts(atFar, { ...cull, clip: { variant: 'pixel', objects: [] } });
          const farDiffer = countDiffer(await scene.ghosts(atFar, cull), whole);
          expect(farDiffer, label).toBeLessThan(apart / 4);
          // about the boundary, some copies on either side: none missing
          for (const lodFarPixels of [20, 24]) {
            const at = countByCopy(await scene.ghosts({ ...surface, lodFarPixels }, cull));
            expect(Math.min(...at), `${label} ${lodFarPixels}`).toBeGreaterThan(300);
          }
        }
      } finally {
        scene.dispose();
      }
    });
  }
});
