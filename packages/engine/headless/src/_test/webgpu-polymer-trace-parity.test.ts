/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import fs from 'node:fs';
import path from 'node:path';
import { SortedArray } from '@molstar/core/data/int';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { now } from '@molstar/core/util/now';
import type { Representation } from '@molstar/graphics/repr/representation';
import { type Structure, StructureElement, StructureProperties } from '@molstar/model/model/structure';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { describe, expect, it } from 'vitest';
import { WebGPU } from './webgpu-module.js';
import { createWebGPUPlugin, warmImagePass } from './webgpu-plugin.js';

// A polymer's trace drawn from its control points against the built mesh of the same segments: a feature a case, the
// two images' difference the measure (where their coverage differs, and how far the shades are apart where both
// cover). The bounds are what the two are apart today, not what they should be: lowered as a difference is closed.

const Size = 512;
const Examples = path.resolve(import.meta.dirname, '../../../../../data/examples');

interface Case {
  readonly name: string;
  /** of both */
  readonly params?: Record<string, unknown>;
  /** the built trace's segments (8 along, 16 around) and the grid of the same (1) */
  readonly segments?: readonly [linear: number, radial: number, tubeLevel: number];
  /** the whole structure from its front, from near it at an angle, or its first nucleic chain */
  readonly view?: 'whole' | 'close' | 'nucleic';
  /** residues 10 to 30 selected */
  readonly mark?: boolean;
  /** the share (%) of the mesh's pixels where one covers and the other does not, at most */
  readonly coverage: number;
  /** the mean difference of the shades (of 255, the largest of a pixel's channels) where both cover, at most */
  readonly shade: number;
}

async function expectParity(file: string, cases: readonly Case[]) {
  const errors: string[] = [];
  const source = file.endsWith('.bcif')
    ? new Uint8Array(fs.readFileSync(path.join(Examples, file)))
    : fs.readFileSync(path.join(Examples, file), 'utf8');
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
  try {
    await plugin.init();
    const canvas = plugin.canvas3d!;
    const device = (canvas.graphics as unknown as { device?: GPUDevice }).device;
    device?.addEventListener('uncapturederror', (e) => errors.push((e as GPUUncapturedErrorEvent).error.message));
    const data = await plugin.builders.data.rawData({ data: source, label: file });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'mmcif');
    const model = await plugin.builders.structure.createModel(trajectory);
    const structure = await plugin.builders.structure.createStructure(model);
    const s = structure.data as Structure;

    let time = now();
    /** a frame of the canvas and one of the image pass, for what they make (the camera's reset, the pipelines) */
    const settle = async () => {
      canvas.commit(true);
      canvas.requestDraw();
      canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
      await canvas.graphics.resources.pending.whenReady();
      // pipelines compile in the background: frames drawn before they are ready skip draws
      await warmImagePass(plugin, { width: Size, height: Size });
      await canvas.graphics.resources.pending.whenReady();
    };
    const image = async () => {
      await settle();
      return (await plugin.getImageRaw({ width: Size, height: Size })).data;
    };

    for (const c of cases) {
      const center = Vec3.clone(s.boundary.sphere.center);
      let radius = s.boundary.sphere.radius;
      const position = Vec3.create(0, 0, 1.3 * radius);
      if (c.view === 'close') Vec3.set(position, 0.35 * radius, 0.2 * radius, 0.55 * radius);
      if (c.view === 'nucleic') {
        const unit = s.units.find((u) => (u as { nucleotideElements?: ArrayLike<number> }).nucleotideElements?.length);
        expect(unit, c.name).toBeDefined();
        Vec3.copy(center, unit!.boundary.sphere.center);
        radius = unit!.boundary.sphere.radius;
        Vec3.set(position, 0.3 * radius, 0.5 * radius, 0.9 * radius);
      }
      const params: Record<string, unknown> = { ...c.params };
      // a plane through the center: what is above it removed ('plane'), by pixel or a chain whole ('chains'), or what
      // is in front of it ('front': the cut seen)
      if (typeof params.clip === 'string') {
        const front = params.clip === 'front';
        params.clip = {
          variant: params.clip === 'chains' ? 'instance' : 'pixel',
          objects: [
            {
              type: 'plane',
              invert: false,
              position: Vec3.clone(center),
              rotation: front ? { axis: Vec3.create(1, 0, 0), angle: 90 } : { axis: Vec3.create(0, 1, 0), angle: 60 },
              scale: Vec3.create(1, 1, 1),
              transform: Mat4.identity(),
            },
          ],
        };
      }
      const [linearSegments, radialSegments, tubeLevel] = c.segments ?? [8, 16, 1];

      const images: Uint8Array[] = [];
      for (const built of [true, false]) {
        const cartoon = await plugin.builders.structure.representation.addRepresentation(structure, {
          type: 'cartoon',
          typeParams: {
            visuals: ['polymer-trace'],
            tryUseGpu: !built,
            quality: 'custom',
            ...(built ? { linearSegments, radialSegments } : { tubeLevel }),
            ...params,
          },
        } as never);
        // the camera's reset to what is added, before it is set
        await settle();
        canvas.camera.setState({
          target: center,
          position: Vec3.add(Vec3(), center, position),
          up: Vec3.create(0, 1, 0),
        });
        if (c.mark) {
          const location = StructureElement.Location.create(s);
          const elements = s.units.map((unit) => {
            location.unit = unit;
            const indices: number[] = [];
            for (let i = 0; i < unit.elements.length; ++i) {
              location.element = unit.elements[i];
              const id = StructureProperties.residue.label_seq_id(location);
              if (id >= 10 && id <= 30) indices.push(i);
            }
            return { unit, indices: SortedArray.ofSortedArray<StructureElement.UnitIndex>(indices) };
          });
          const repr = cartoon.cell!.obj!.data.repr as Representation<Structure>;
          canvas.mark({ loci: StructureElement.Loci(s, elements), repr }, MarkerAction.Select);
        }
        images.push(Uint8Array.from(await image()));
        await plugin.build().delete(cartoon.ref).commit();
      }

      const [mesh, tube] = images;
      // not the background's (the first pixel's)
      const covers = (p: Uint8Array, i: number) => p[i] !== p[0] || p[i + 1] !== p[1] || p[i + 2] !== p[2];
      let covered = 0;
      let apart = 0;
      let both = 0;
      let shade = 0;
      for (let i = 0; i < mesh.length; i += 4) {
        const m = covers(mesh, i);
        const t = covers(tube, i);
        if (m) covered += 1;
        if (m !== t) apart += 1;
        else if (m) {
          both += 1;
          shade += Math.max(
            Math.abs(mesh[i] - tube[i]),
            Math.abs(mesh[i + 1] - tube[i + 1]),
            Math.abs(mesh[i + 2] - tube[i + 2]),
          );
        }
      }
      // a trace across the canvas
      expect(covered, c.name).toBeGreaterThan(Size * Size * 0.01);
      expect((100 * apart) / covered, `${c.name}: coverage`).toBeLessThan(c.coverage);
      expect(shade / both, `${c.name}: shade`).toBeLessThan(c.shade);
    }
    expect(errors).toEqual([]);
  } finally {
    plugin.dispose();
  }
}

describe.skipIf(!WebGPU.module)('a polymer trace drawn from its control points against the built mesh', () => {
  it('draws helices, sheets and coils as the mesh does', async () => {
    await expectParity('1crn.cif', [{ name: 'default', coverage: 3.5, shade: 10 }]);
  });

  it("draws the mesh's profiles, sizes, segments, clipping, caps, transparency and marking", {
    tags: ['medium'],
  }, async () => {
    await expectParity('1crn.cif', [
      { name: 'close', view: 'close', coverage: 3.5, shade: 8 },
      { name: 'rounded helices', view: 'close', params: { helixProfile: 'rounded' }, coverage: 3.5, shade: 9 },
      { name: 'square helices', view: 'close', params: { helixProfile: 'square' }, coverage: 3.5, shade: 8 },
      { name: 'sizes', params: { sizeFactor: 0.35, aspectRatio: 3, arrowFactor: 0 }, coverage: 2, shade: 8 },
      { name: '16 along, 32 around', view: 'close', segments: [16, 32, 0], coverage: 4, shade: 9 },
      // four around the plank of the mesh's four radial segments, its sides by their faces
      { name: '2 along, 4 around', segments: [2, 4, 3], coverage: 6, shade: 20 },
      { name: '1 along, 2 around', segments: [1, 2, 4], coverage: 3, shade: 18 },
      { name: 'tubular helices', params: { tubularHelices: true }, coverage: 2.5, shade: 7 },
      { name: 'tubular helices, close', view: 'close', params: { tubularHelices: true }, coverage: 2, shade: 5 },
      {
        name: 'round caps',
        view: 'close',
        params: { tubularHelices: true, roundCap: true },
        coverage: 3,
        shade: 6,
      },
      { name: 'transparent', params: { alpha: 0.5 }, coverage: 3.5, shade: 6.5 },
      { name: 'clipped', params: { clip: 'plane' }, coverage: 5.5, shade: 15 },
      { name: 'marked', mark: true, coverage: 3, shade: 13 },
      // a solid interior: the cut closed by caps, the stencil's as a mesh's
      {
        name: 'capped',
        params: { clip: 'front', solidInterior: true, tubularHelices: true },
        coverage: 6.5,
        shade: 7,
      },
      {
        name: 'capped, close',
        view: 'close',
        params: { clip: 'front', solidInterior: true },
        coverage: 5.5,
        shade: 11,
      },
      {
        name: 'capped, levels by the distance',
        params: { clip: 'front', solidInterior: true, tubularHelices: true, lodTolerance: 0.5 },
        coverage: 6.5,
        shade: 7,
      },
      // culled on the GPU: a record a chain and level, by the level's grid
      { name: 'culled on the GPU', params: { gpuCulling: true, lodTolerance: 0.5 }, coverage: 3.5, shade: 10 },
      {
        name: 'capped, culled on the GPU',
        params: { gpuCulling: true, clip: 'front', solidInterior: true, tubularHelices: true, lodTolerance: 0.5 },
        coverage: 6.5,
        shade: 7,
      },
    ]);
  });

  it('draws nucleic strands as the mesh does', { tags: ['medium'] }, async () => {
    await expectParity('1tup.bcif', [
      { name: 'default', coverage: 1.5, shade: 5 },
      { name: 'nucleic', view: 'nucleic', coverage: 1.2, shade: 5 },
      { name: 'elliptical', view: 'nucleic', params: { nucleicProfile: 'elliptical' }, coverage: 1.2, shade: 5 },
      { name: 'chains clipped whole', params: { clip: 'chains' }, coverage: 1.5, shade: 5 },
    ]);
  });

  it('draws a long chain, made in pieces, as the mesh does', { tags: ['medium'] }, async () => {
    await expectParity('AF-P04637-F1-model_v6.bcif', [
      { name: 'default', coverage: 1.5, shade: 6 },
      { name: 'close', view: 'close', coverage: 2, shade: 7 },
      { name: 'capped', params: { clip: 'front', solidInterior: true }, coverage: 2, shade: 7 },
    ]);
  });

  it('draws coarse chains as the mesh does', { tags: ['medium'] }, async () => {
    await expectParity('ihm-coarse-8zzh.cif', [{ name: 'default', coverage: 1, shade: 3 }]);
  });
});
