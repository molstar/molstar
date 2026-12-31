/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { GridPositions } from '@molstar/core/math/geometry/grid-positions';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import type { GraphicsRenderObject } from '@molstar/graphics/gl/render-object';
import { ParticlesRepresentation3D } from '@molstar/engine/state/transforms/particles/representation';
import { WebGPU } from './webgpu-module.js';
import { Tolerance, Part, createScene, getHeldSurfaces, covered } from './particle-target-scene.js';

describe.skipIf(!WebGPU.module)("a particle target's surfaces past the GPU's limits on WebGPU", () => {
  it(
    "draws blob surfaces past the GPU's limits at a coarser grid, or by the CPU, no copy missing",
    { tags: ['medium'] },
    async () => {
      const { plugin, close, errors, draw } = await createScene(Part);
      const compute = plugin.canvas3d!.graphics.compute! as { maxStorageBufferSize: number };
      const limit = compute.maxStorageBufferSize;
      try {
        const held = await getHeldSurfaces(plugin);
        // from afar, near, then jumped to a copy: the frame drawn at once, and once settled
        const blob = (structure: object, params = {}) =>
          draw(
            { quality: 'custom', resolution: 0.5, blobSize: 12, tryUseGpu: true, ...structure },
            [2.5, 0.25],
            params,
            [0],
            'blob-surface',
            { jump: 0, samplesFrom: 2 },
          );
        const leveled = { lodTolerance: Tolerance, lodFarPixels: 1 };
        // the vertex arena made at the device's limit, the view's center by the first list drawn
        await blob(leveled);
        const full = await blob(leveled);
        const fullCpu = await blob({ ...leveled, tryUseGpu: false });
        expect(full.objects).toEqual(['texture-mesh']);
        type Drawn = Awaited<ReturnType<typeof blob>>;
        const same = (drawn: Drawn, as: Drawn, label: string) => {
          const pairs = [...as.images, as.first!, as.settled!].map((image, i) => [
            image,
            [...drawn.images, drawn.first!, drawn.settled!][i],
          ]);
          pairs.forEach(([a, b], i) => {
            expect(covered(a), `${label} ${i}`).toBeGreaterThan(200);
            expect(covered(b), `${label} ${i}`).toBeGreaterThan(covered(a) * 0.95);
            expect(covered(b), `${label} ${i}`).toBeLessThan(covered(a) * 1.05);
          });
        };
        // the finest grids' bricks past it, a coarser one's not: every level on the GPU still, near no octahedron
        compute.maxStorageBufferSize = 1024 * 1024;
        const coarser = await blob(leveled);
        expect(coarser.objects).toEqual(['texture-mesh']);
        expect(coarser.surfaces).toBeGreaterThan(1);
        same(coarser, full, 'coarser');
        // the grid asked for alone: the CPU's at that grid
        expect((await blob({ lodTolerance: 0 })).types).toEqual(['mesh']);
        // its atoms' grouping past it: the CPU's at any grid, on the page store too
        compute.maxStorageBufferSize = 4 * 1024;
        const cpu = await blob(leveled);
        expect(new Set(cpu.objects)).toEqual(new Set(['mesh']));
        same(cpu, fullCpu, 'cpu');
        const stored = await blob(leveled, { pageStore: 'on' });
        expect(stored.kinds).not.toContain('texture-mesh');
        expect(covered(stored.settled!)).toBeGreaterThan(covered(full.settled!) * 0.85);
        // the limit as it was: the GPU's again
        compute.maxStorageBufferSize = limit;
        expect((await blob(leveled)).objects).toEqual(['texture-mesh']);
        expect(await getHeldSurfaces(plugin)).toBe(held);
        expect(errors).toEqual([]);
      } finally {
        compute.maxStorageBufferSize = limit;
        await close();
      }
    },
    120_000,
  );

  // a level's field past the limits at its grid, or its triangles
  const pastLimits = [
    ['molecular-surface', 64],
    ['gaussian-surface', 4],
  ] as const;
  it.each(pastLimits)(
    "draws the levels of a %s past the GPU's limits by coarser ones, no copy missing",
    { tags: ['medium'] },
    async (type, limitKb) => {
      const { plugin, close, errors, draw } = await createScene(Part);
      const compute = plugin.canvas3d!.graphics.compute! as { maxStorageBufferSize: number };
      const limit = compute.maxStorageBufferSize;
      try {
        const held = await getHeldSurfaces(plugin);
        // from afar, near, then jumped to a copy: the frame drawn at once, and once settled
        const surface = (params = {}) =>
          draw(
            {
              quality: 'custom',
              resolution: 1,
              tryUseGpu: true,
              lodTolerance: Tolerance,
              lodFarPixels: 1,
            },
            [2.5, 1],
            params,
            [0],
            type,
            { jump: 0 },
          );
        // the pixels of the copies, not of the background's shade
        const drawnPixels = (image: number[]) => {
          let n = 0;
          for (let k = 0; k < image.length; k += 4) if (image[k] < 240) n++;
          return n;
        };
        for (const params of [{}, { pageStore: 'on' }]) {
          compute.maxStorageBufferSize = limit;
          // the vertex arena made at the device's limit, the view's center by the first list drawn
          await surface(params);
          const full = await surface(params);
          compute.maxStorageBufferSize = limitKb * 1024;
          const limited = await surface(params);
          const label = JSON.stringify(params);
          // surfaces of the arena, the grids' too: a mesh of the CPU's among them would not be drawn
          expect(limited.kinds, label).toEqual(full.kinds);
          // (the store's surfaces are not a merged object's: not counted)
          if (!('pageStore' in params)) {
            expect(limited.surfaces, label).toBeGreaterThan(1);
            // a molecular surface's every level made, its field at a grid that fits
            if (type === 'molecular-surface') expect(limited.surfaces, label).toBe(full.surfaces);
          }
          // nor the CPU's once its limits are known
          expect((await surface(params)).kinds, label).toEqual(full.kinds);
          const images = [...limited.images, limited.first!, limited.settled!];
          [...full.images, full.first!, full.settled!].forEach((image, i) => {
            expect(drawnPixels(image), `${label} ${i}`).toBeGreaterThan(50);
            // coarser, so thinner
            expect(drawnPixels(images[i]), `${label} ${i}`).toBeGreaterThan(drawnPixels(image) * 0.65);
            expect(drawnPixels(images[i]), `${label} ${i}`).toBeLessThan(drawnPixels(image) * 1.3);
          });
        }
        compute.maxStorageBufferSize = limit;
        expect(await getHeldSurfaces(plugin)).toBe(held);
        expect(errors).toEqual([]);
      } finally {
        compute.maxStorageBufferSize = limit;
        await close();
      }
    },
    120_000,
  );

  it(
    'draws a molecular surface the GPU cannot draw by the CPU, then and from then on',
    { tags: ['medium'] },
    async () => {
      const { plugin, close, errors, image, list, withTargets, filled } = await createScene(1);
      const canvas = plugin.canvas3d!;
      const compute = canvas.graphics.compute! as { maxStorageBufferSize: number };
      const limit = compute.maxStorageBufferSize;
      const reports: string[] = [];
      const sub = canvas.graphics.resources.outOfMemory.subscribe((m) => reports.push(m));
      try {
        const at = GridPositions.get(list.cell!.obj!.data.coordinates, 0, Vec3()) as Vec3;
        canvas.setProps({ camera: { ...canvas.props.camera, manualReset: true } });
        canvas.camera.setState({
          target: at,
          position: Vec3.add(Vec3(), at, Vec3.create(0, 0, 120)),
          up: Vec3.create(0, 1, 0),
          radius: 40,
          radiusMax: 40,
        });
        const drawn = async (type: string) => {
          const repr = await plugin
            .build()
            .to(withTargets)
            .apply(ParticlesRepresentation3D, {
              type: {
                name: 'target',
                params: {
                  structure: { type, quality: 'custom', resolution: 1, tryUseGpu: true, lodTolerance: 0 },
                },
              },
              sizeTheme: { name: 'particle-size', params: { scale: 1, defaultSize: 50 } },
            } as never)
            .commit();
          const pixels = await image();
          const types = (repr.cell!.obj!.data.repr.renderObjects as GraphicsRenderObject[]).map((o) => o.type);
          await plugin.build().delete(repr.ref).commit();
          return { pixels, types };
        };
        // the vertex arena made at the device's limit (a surface on the GPU)
        const gpu = await drawn('gaussian-surface');
        expect(gpu.types).toEqual(['texture-mesh']);
        // the limit below the field's band on the GPU and the CPU's bricks alike
        compute.maxStorageBufferSize = 16 * 1024;
        const unfit = await drawn('molecular-surface');
        expect(reports.some((m) => /too large for the GPU's storage buffers/.test(m))).toBe(true);
        expect(unfit.types).toEqual(['mesh']);
        expect(filled(unfit.pixels)).toBeGreaterThan(100);
        // the limit as it was: the target's marked, the CPU's mesh again
        compute.maxStorageBufferSize = limit;
        const again = await drawn('molecular-surface');
        expect(again.types).toEqual(['mesh']);
        expect(errors).toEqual([]);
      } finally {
        compute.maxStorageBufferSize = limit;
        sub.unsubscribe();
        await close();
      }
    },
    120_000,
  );
});
