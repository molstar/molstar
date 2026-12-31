/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { GridPositions } from '@molstar/core/math/geometry/grid-positions';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { getMergedMembers, type GraphicsRenderObject, isMergedRenderObject } from '@molstar/graphics/gl/render-object';
import { Particle } from '@molstar/model/model/particles/particle-list';
import { StructureElement, StructureProperties } from '@molstar/model/model/structure';
import { ParticlesRepresentation3D } from '@molstar/engine/state/transforms/particles/representation';
import { WebGPU } from './webgpu-module.js';
import { Size, Blob, Tolerance, Part, createScene, differing, covered } from './particle-target-scene.js';

describe.skipIf(!WebGPU.module)("a particle target's cartoon on WebGPU", () => {
  it("draws a structure target's traces as a tube, a copy at the grid of its distance; a sites target's by its trace", {
    tags: ['medium'],
  }, async () => {
    // (few copies: their grids are what is told)
    const { close, errors, draw, usePack } = await createScene(20);
    try {
      // the grids 16/32 and 2/4 for all, and from 16/32 on by the distance
      const settings = [
        { quality: 'medium', lodTolerance: 0 },
        { quality: 'lowest', lodTolerance: 0 },
        { quality: 'medium', lodTolerance: 2 },
      ];
      // from three radii off the list, then from inside a copy (the near plane through it; its view's radius stays)
      const far: number[][] = [];
      for (const structure of settings) {
        const drawn = await draw(structure, [3], {}, [0], 'cartoon', { samplesFrom: 3 });
        expect(drawn.kinds).toEqual(['tubes']);
        far.push(drawn.images[0]);
      }
      const near: number[][] = [];
      for (const structure of settings) near.push((await draw(structure, [], {}, [0], 'cartoon')).images[0]);
      const [fine, coarse, leveled] = settings.map((_, k) => [near[k], far[k]]);
      const spheres = await draw({ quality: 'medium' }, [], {}, [0], 'spacefill');
      expect(spheres.kinds).toEqual(['spheres']);

      // traces across the view, not the atoms' spheres
      expect(covered(fine[0])).toBeGreaterThan(Size * Size * 0.1);
      expect(covered(fine[0])).toBeLessThan(covered(spheres.images[0]) * 0.7);
      expect(covered(fine[1])).toBeGreaterThan(100);
      // the grids told apart close up; the copy a view is in at the finest
      const apart = differing(fine[0], coarse[0]);
      expect(apart).toBeGreaterThan(200);
      expect(differing(leveled[0], fine[0])).toBeLessThan(apart / 10);
      // far off: coarser grids, the copies still drawn
      expect(differing(leveled[1], fine[1])).toBeGreaterThan(0);
      expect(covered(leveled[1])).toBeGreaterThan(covered(fine[1]) * 0.5);

      // culled on the GPU, few as the copies are, unless off: by the CPU the same copies at the same grids
      const onGpu: boolean[] = [];
      const watch = (r: { renderObjects: readonly unknown[] }) => {
        for (const o of r.renderObjects as GraphicsRenderObject[]) {
          const { gpuCulling } = o.values as { gpuCulling?: { ref: { value: boolean } } };
          onGpu.push(isMergedRenderObject(o) && !!gpuCulling?.ref.value);
        }
      };
      const drawWatched = async (params: object) =>
        (await draw(settings[2], [], params, [0], 'cartoon', { onView: watch })).images[0];
      const byGpu = await drawWatched({});
      expect(onGpu).toEqual([true]);
      onGpu.length = 0;
      const byCpu = await drawWatched({ gpuCulling: false });
      expect(onGpu).toEqual([false]);
      expect(differing(byCpu, byGpu)).toBeLessThan(apart / 10);

      // the target as sites of a pack, their trace with them: the same tubes (a point within the sites' grid)
      expect(await usePack()).toBe(46);
      const sites = await draw(settings[0], [], {}, [0], 'cartoon');
      expect(sites.kinds).toEqual(['tubes']);
      expect(differing(sites.images[0], fine[0])).toBeLessThan(apart / 10);
      const sitesLeveled = await draw(settings[2], [], {}, [0], 'cartoon');
      expect(differing(sitesLeveled.images[0], leveled[0])).toBeLessThan(apart / 10);
      // no cap where the near plane cuts a tube, whatever the targets' solid interior (on by default)
      const hollow = await draw({ ...settings[0], solidInterior: false }, [], {}, [0], 'cartoon');
      expect(differing(hollow.images[0], sites.images[0])).toBe(0);
      expect(errors).toEqual([]);
    } finally {
      await close();
    }
  });

  it(
    "draws a target's copies within the object's distances alone, at their levels: two bands the whole",
    {
      tags: ['medium'],
    },
    async () => {
      const { plugin, close, errors, draw } = await createScene(Part);
      try {
        const canvas = plugin.canvas3d!;
        for (const [type, structure] of [
          ['blob-surface', { lodTolerance: Tolerance, tryUseGpu: false }],
          ['blob-surface', { lodTolerance: 0, tryUseGpu: false }],
          ['blob-surface', { lodTolerance: Tolerance, tryUseGpu: true }],
          ['gaussian-surface', { lodTolerance: Tolerance, tryUseGpu: true }],
          ['molecular-surface', { lodTolerance: Tolerance, tryUseGpu: true }],
          ['cartoon', { lodTolerance: Tolerance }],
        ] as const) {
          const label = `${type} ${JSON.stringify(structure)}`;
          const whole = (await draw(structure, [1], {}, [0], type)).images[0];
          // the view's distance to the list's center: copies on both sides of it
          const split = canvas.boundingSphere.radius;
          const near = (await draw(structure, [1], { lod: Vec3.create(0, split, 0) }, [0], type)).images[0];
          const far = (await draw(structure, [1], { lod: Vec3.create(split, 1e12, 0) }, [0], type)).images[0];
          const mask = (image: number[]) => {
            const m = new Uint8Array(image.length / 4);
            for (let k = 0; k < m.length; ++k) {
              m[k] =
                image[k * 4] !== image[0] || image[k * 4 + 1] !== image[1] || image[k * 4 + 2] !== image[2] ? 1 : 0;
            }
            return m;
          };
          const [w, n, f] = [mask(whole), mask(near), mask(far)];
          let all = 0;
          let inNear = 0;
          let inFar = 0;
          let missing = 0;
          let extra = 0;
          for (let k = 0; k < w.length; ++k) {
            all += w[k];
            inNear += n[k];
            inFar += f[k];
            if (w[k] && !n[k] && !f[k]) missing += 1;
            // (a value off at an edge the samples' rounding)
            const isOff = (image: number[]) => [0, 1, 2].some((c) => Math.abs(image[k * 4 + c] - image[c]) > 2);
            if (!w[k] && (isOff(near) || isOff(far))) extra += 1;
          }
          // each band a part, nothing beyond the whole, and no copy in neither (a seam of a few pixels where a copy
          // is cut at the boundary without levels; with them a copy there is drawn by both)
          expect(inNear, label).toBeGreaterThan(all / 5);
          expect(inFar, label).toBeGreaterThan(all / 5);
          expect(inNear, label).toBeLessThan(all);
          expect(inFar, label).toBeLessThan(all);
          expect(extra, label).toBe(0);
          expect(missing, label).toBeLessThan(all / 100);
        }
        expect(errors).toEqual([]);
      } finally {
        await close();
      }
    },
    180_000,
  );

  it(
    "names a copy and its atom by a pick on a target: a cartoon's the residue's trace atom",
    {
      tags: ['medium'],
    },
    async () => {
      // the picks on one copy: a part of the list around it
      const { close, errors, picking, list, structure } = await createScene(30);
      try {
        // an element's index in the structure (its units' elements one after the other): its atom's name
        const names: string[] = [];
        const location = StructureElement.Location.create(structure);
        for (const unit of structure.units) {
          location.unit = unit;
          for (let i = 0; i < unit.elements.length; ++i) {
            location.element = unit.elements[i];
            names.push(StructureProperties.atom.label_atom_id(location));
          }
        }
        for (const [type, extra] of [
          ['cartoon', {}],
          ['gaussian-surface', { tryUseGpu: true }],
          ['gaussian-surface', { tryUseGpu: false }],
          ['molecular-surface', { tryUseGpu: true }],
          ['molecular-surface', { tryUseGpu: false }],
          ['spacefill', {}],
        ] as const) {
          const picks = await picking(type, extra, 0);
          const label = `${type} ${JSON.stringify(extra)}`;
          expect(picks.length, label).toBeGreaterThan(10);
          const groups = new Set(picks.map((p) => p.group));
          // atoms across the copy, not one group for all
          expect(groups.size, label).toBeGreaterThan(8);
          for (const { group, loci } of picks) {
            expect(group, label).toBeLessThan(names.length);
            if (type === 'cartoon') expect(names[group], label).toBe('CA');
            // and the copy picked
            expect(Particle.isLoci(loci as never), label).toBe(true);
          }
        }
        expect(list.cell!.obj!.data.count).toBeGreaterThan(1);
        expect(errors).toEqual([]);
      } finally {
        await close();
      }
    },
    120_000,
  );

  it(
    "draws a tile-ordered pack's targets as those of the pack by target",
    { tags: ['medium'] },
    async () => {
      const { plugin, close, errors, createPack, image, list, filled } = await createScene();
      try {
        const canvas = plugin.canvas3d!;
        const byTarget = await createPack();
        const tiled = await createPack(undefined, 2);
        const at = GridPositions.get(list.cell!.obj!.data.coordinates, 0, Vec3()) as Vec3;
        const drawn = async (source: { ref: string }, type: string) => {
          const repr = await plugin
            .build()
            .to(source)
            .apply(ParticlesRepresentation3D, {
              type: { name: 'target', params: { structure: { type, ...Blob, lodTolerance: Tolerance } } },
              sizeTheme: { name: 'particle-size', params: { scale: 1, defaultSize: 50 } },
            } as never)
            .commit();
          canvas.setProps({ camera: { ...canvas.props.camera, manualReset: true } });
          canvas.camera.setState({
            target: at,
            position: Vec3.add(Vec3(), at, Vec3.create(0, 0, 260)),
            up: Vec3.create(0, 1, 0),
            radius: 90,
            radiusMax: 90,
          });
          const pixels = await image();
          await plugin.build().delete(repr.ref).commit();
          return pixels;
        };
        for (const type of ['cartoon', 'gaussian-surface', 'molecular-surface', 'blob-surface']) {
          const a = await drawn(byTarget.list, type);
          const b = await drawn(tiled.list, type);
          expect(filled(a), type).toBeGreaterThan(200);
          // the same pixels covered but at edges (a tile-ordered pack's poses are packed otherwise): a copy's color
          // goes by its index, another in the tiles' order
          let apart = 0;
          const back = (image: number[], k: number) =>
            image[k] === image[0] && image[k + 1] === image[1] && image[k + 2] === image[2];
          for (let k = 0; k < a.length; k += 4) if (back(a, k) !== back(b, k)) apart++;
          expect(apart, `${type}: ${filled(a)} ${filled(b)}`).toBeLessThan(filled(a) * 0.03);
        }
        expect(errors).toEqual([]);
      } finally {
        await close();
      }
    },
    120_000,
  );

  it('draws a sites target whose trace is over 2,048 points as one tube, as its chains in two traces', {
    tags: ['medium'],
  }, async () => {
    // a few copies: the trace is the target's, whatever the copies
    const { plugin, close, errors, createPack, image, list } = await createScene(2);
    try {
      const canvas = plugin.canvas3d!;
      // 48 chains of 46 points: one tube
      const of = 48;
      const whole = await createPack({ from: 0, to: of, of });
      expect(whole.count).toBe(46 * of);
      expect(whole.count).toBeGreaterThan(2048);
      // the same chains as two traces, a tube each
      const halves = [await createPack({ from: 0, to: of / 2, of }), await createPack({ from: of / 2, to: of, of })];
      const at = GridPositions.get(list.cell!.obj!.data.coordinates, 0, Vec3()) as Vec3;
      const drawn = async (lists: { list: { ref: string } }[]) => {
        const reprs = [];
        for (const { list } of lists) {
          reprs.push(
            await plugin
              .build()
              .to(list)
              .apply(ParticlesRepresentation3D, {
                type: {
                  name: 'target',
                  params: { structure: { type: 'cartoon', quality: 'lowest', lodTolerance: 0 } },
                },
                sizeTheme: { name: 'particle-size', params: { scale: 1, defaultSize: 50 } },
              } as never)
              .commit(),
          );
        }
        canvas.setProps({ camera: { ...canvas.props.camera, manualReset: true } });
        canvas.camera.setState({
          target: at,
          position: Vec3.add(Vec3(), at, Vec3.create(0, 0, 260)),
          up: Vec3.create(0, 1, 0),
          radius: 90,
          radiusMax: 90,
        });
        const pixels = await image();
        const tubes = reprs
          .flatMap((r) => r.cell!.obj!.data.repr.renderObjects as GraphicsRenderObject[])
          .flatMap((o) => (isMergedRenderObject(o) ? getMergedMembers(o) : [o]))
          .filter((o) => o.type === 'tubes').length;
        for (const r of reprs) await plugin.build().delete(r.ref).commit();
        return { pixels, tubes };
      };
      const cut = await drawn([whole]);
      const uncut = await drawn(halves);
      // one tube of the one trace; a tube each of the two traces
      expect(cut.tubes).toBe(1);
      expect(uncut.tubes).toBe(2);
      expect(covered(cut.pixels)).toBeGreaterThan(Size * Size * 0.05);
      expect(differing(cut.pixels, uncut.pixels)).toBe(0);
      expect(errors).toEqual([]);
    } finally {
      await close();
    }
  });
});
