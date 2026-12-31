/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { describe, expect, it } from 'vitest';
import { now } from '@molstar/core/util/now';
import { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { getSphereRasterKernels } from '@molstar/graphics/gl/compute/sphere-raster';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
// contexts of their own (`own`): two at once compared (what one compiles, the other does not)
import { WebGPU } from './webgpu-module.js';

const readExample = (name: string) =>
  readFileSync(new URL(`../../../../../data/examples/${name}`, import.meta.url), 'utf8');

async function createPlugin(sphereRaster: 'on' | 'off') {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 64, height: 64 }, { own: true });
  await plugin.init();
  plugin.canvas3d!.setProps({
    renderer: { sphereRaster, sphereRasterRadius: 32 },
    camera: { mode: 'perspective' } as never,
    postprocessing: { occlusion: { name: 'off', params: {} }, outline: { name: 'off', params: {} } },
  });
  let time = now();
  const frame = () => {
    plugin.canvas3d!.requestDraw();
    plugin.canvas3d!.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
  };
  return { plugin, frame };
}

const Pdb = `ATOM      1  N   ALA A   1      -1.458   0.000   0.000  1.00  0.00           N
ATOM      2  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C
ATOM      3  C   ALA A   1       0.551   1.420   0.000  1.00  0.00           C
ATOM      4  O   ALA A   1      -0.200   2.390   0.000  1.00  0.00           O
ATOM      5  CB  ALA A   1       0.540  -0.760  -1.210  1.00  0.00           C
END
`;

/** Pixel clipping by a plane through the residue */
const Clipped = {
  variant: 'pixel',
  objects: [
    {
      type: 'plane',
      invert: false,
      position: Vec3.create(0, 0, 0),
      rotation: { axis: Vec3.create(1, 0, 0), angle: 90 },
      scale: Vec3.create(1, 1, 1),
      transform: Mat4.identity(),
    },
  ],
};

/** 1cbs, or `small`: one residue; its representation */
async function addSpacefill(plugin: HeadlessPluginContext, small = false, typeParams: { [k: string]: unknown } = {}) {
  const data = await plugin.builders.data.rawData(
    small ? { data: Pdb, label: 'test' } : { data: readExample('1cbs_updated.cif'), label: '1cbs' },
  );
  const trajectory = await plugin.builders.structure.parseTrajectory(data, small ? 'pdb' : 'mmcif');
  const model = await plugin.builders.structure.createModel(trajectory);
  const structure = await plugin.builders.structure.createStructure(model);
  // the structure's spheres as one plain object, which the raster takes with 'on' (a merged one only culled on the GPU)
  return plugin.builders.structure.representation.addRepresentation(structure, {
    type: 'spacefill',
    typeParams: { visuals: ['structure-element-sphere'], ...typeParams } as never,
  });
}

/** The first frame after the objects were added: the pipelines it compiled (the raster's kernels too), whether the raster drew */
async function firstFrame(plugin: HeadlessPluginContext, frame: () => void) {
  const { graphics } = plugin.canvas3d!;
  const { pending } = graphics.resources;
  // what was prepared is ready by now
  await pending.whenReady();
  const resolves = graphics.stats.sphereRasterResolves;
  const before = pending.trackedCount;
  frame();
  const compiled = pending
    .trackedSince(before)
    .filter((label) => /^(pipeline |kernel pipeline sphere-raster)/.test(label));
  const rasterDrawn = graphics.stats.sphereRasterResolves > resolves;
  await pending.whenReady();
  expect(graphics.takeErrors?.() ?? []).toEqual([]);
  return { compiled, rasterDrawn };
}

// with the sphere raster on, what is prepared covers the raster: its kernels and the resolve's pipeline (the opaque
// pass's requests), so the first frame after the commit draws the raster's spheres instead of the impostors. Each case
// on new devices (the first frame's compiles are what it tests); medium: 1cbs, a second or more a case
describe.skipIf(!WebGPU.module)('sphere raster prepared on WebGPU', () => {
  // quick: one residue, prepared
  it.each([
    ['one residue', false, false],
    ['one residue traced', true, false],
    ['one residue clipped', false, true],
  ])(
    'while representations build: drawn in the first frame, %s',
    async (_, isTraced, isClipped) => {
      const { plugin, frame } = await createPlugin('on');
      try {
        const canvas = plugin.canvas3d!;
        if (!canvas.graphics.capabilities.atomicMinMax64) return;
        canvas.setProps({ illumination: { ...canvas.props.illumination, enabled: isTraced } });
        frame();
        await canvas.graphics.resources.pending.whenReady();
        await addSpacefill(plugin, true, isClipped ? { clip: Clipped } : {});
        // the resolve drawn: its pipeline and the kernels were ready (else the impostors draw that frame)
        const { compiled, rasterDrawn } = await firstFrame(plugin, frame);
        expect(compiled).toEqual([]);
        expect(rasterDrawn).toBe(true);
        // the kernels of the views drawn only: of the farthest backs with illumination, clipping where objects are
        const compute = canvas.graphics.compute!;
        expect(compute.hasKernels(getSphereRasterKernels(false, false))).toBe(!isClipped);
        expect(compute.hasKernels(getSphereRasterKernels(false, true))).toBe(isClipped);
        expect(compute.hasKernels(getSphereRasterKernels(true, false))).toBe(isTraced);
        expect(compute.hasKernels(getSphereRasterKernels(true, true))).toBe(false);
      } finally {
        plugin.dispose();
      }
    },
    60_000,
  );

  // the kernels of clipping are compiled when an object is first clipped: no frame waits for them
  it('drawn by the impostors where it is first clipped, by the raster once the kernels are ready', async () => {
    const { plugin, frame } = await createPlugin('on');
    try {
      const canvas = plugin.canvas3d!;
      const { graphics } = canvas;
      if (!graphics.capabilities.atomicMinMax64) return;
      frame();
      await graphics.resources.pending.whenReady();
      const repr = await addSpacefill(plugin, true);
      expect((await firstFrame(plugin, frame)).rasterDrawn).toBe(true);

      canvas.prepareObjects = () => {};
      await plugin
        .build()
        .to(repr)
        .update((old: any) => {
          old.type.params.clip = Clipped;
        })
        .commit();
      const compute = graphics.compute!;
      expect(compute.hasKernels(getSphereRasterKernels(false, true))).toBe(false);
      const resolves = graphics.stats.sphereRasterResolves;
      frame();
      expect(graphics.stats.sphereRasterResolves).toBe(resolves);
      // in the background: a kernel made before its pipeline is ready would compile it in the frame
      expect(compute.hasKernels(getSphereRasterKernels(false, true))).toBe(false);
      await graphics.resources.pending.whenReady();
      expect(compute.hasKernels(getSphereRasterKernels(false, true))).toBe(true);
      expect((await firstFrame(plugin, frame)).rasterDrawn).toBe(true);
    } finally {
      plugin.dispose();
    }
  }, 60_000);

  for (const prepare of [true, false]) {
    it(
      `while representations build: ${prepare ? 'drawn' : 'without it, not drawn'} in the first frame`,
      { tags: ['medium'] },
      async () => {
        const { plugin, frame } = await createPlugin('on');
        try {
          const canvas = plugin.canvas3d!;
          if (!canvas.graphics.capabilities.atomicMinMax64) return;
          if (!prepare) canvas.prepareObjects = () => {};
          frame();
          await canvas.graphics.resources.pending.whenReady();
          await addSpacefill(plugin);
          const { compiled, rasterDrawn } = await firstFrame(plugin, frame);
          // the resolve drawn: its pipeline and the kernels were ready (else the impostors draw that frame)
          if (prepare) expect(compiled).toEqual([]);
          expect(rasterDrawn).toBe(prepare);
        } finally {
          plugin.dispose();
        }
      },
      120_000,
    );
  }

  it(
    'by a recorded precompile list (its stand-ins), before the objects exist',
    { tags: ['medium'] },
    async () => {
      const a = await createPlugin('off');
      const b = await createPlugin('on');
      try {
        if (!b.plugin.canvas3d!.graphics.capabilities.atomicMinMax64) return;
        const canvasA = a.plugin.canvas3d!;
        canvasA.resetPrecompileList();
        await addSpacefill(a.plugin);
        // recorded at the commit
        canvasA.commit(true);
        const list = JSON.parse(JSON.stringify(canvasA.getPrecompileList()));
        expect(list.objects.some((o: { type: string }) => o.type === 'spheres')).toBe(true);

        const canvasB = b.plugin.canvas3d!;
        // the list under test only
        canvasB.prepareObjects = () => {};
        b.frame();
        await canvasB.graphics.resources.pending.whenReady();
        await canvasB.precompile(list);
        await addSpacefill(b.plugin);
        // the resolve drawn: its pipeline and the kernels were ready (else the impostors draw that frame)
        const { compiled, rasterDrawn } = await firstFrame(b.plugin, b.frame);
        expect(rasterDrawn).toBe(true);
        expect(compiled).toEqual([]);
      } finally {
        a.plugin.dispose();
        b.plugin.dispose();
      }
    },
    120_000,
  );
});
