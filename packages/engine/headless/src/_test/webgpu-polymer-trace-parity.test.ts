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
import { createWebGPUPlugin } from './webgpu-plugin.js';

// A polymer's trace drawn from its control points against the built mesh of the same segments: a feature a case, the
// two images' difference the measure (where their coverage differs, and how far the shades are apart where both
// cover). The bounds are what the two are apart today, not what they should be: lowered as a difference is closed.

const Size = 512;
const Examples = path.resolve(import.meta.dirname, '../../../../../data/examples');

interface Case {
  readonly name: string;
  /** of both */
  readonly params?: Record<string, unknown>;
  /** of the tube alone */
  readonly tubeParams?: Record<string, unknown>;
  /** the built trace's segments (8 along, 16 around) and the grid of the same (1) */
  readonly segments?: readonly [linear: number, radial: number, tubeLevel: number];
  /** the whole structure from its front, from near it at an angle, or its first nucleic chain, or from near that */
  readonly view?: 'whole' | 'close' | 'nucleic' | 'near';
  /** residues 10 to 30 selected */
  readonly mark?: boolean;
  /** the share (%) of the mesh's pixels where one covers and the other does not, at most */
  readonly coverage: number;
  /** the mean difference of the shades (of 255, the largest of a pixel's channels) where both cover, at most */
  readonly shade: number;
}

async function expectParity(file: string, cases: readonly Case[], multiSample = false) {
  const errors: string[] = [];
  const source = file.endsWith('.bcif')
    ? new Uint8Array(fs.readFileSync(path.join(Examples, file)))
    : fs.readFileSync(path.join(Examples, file), 'utf8');
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size }, { multiSample });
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
    /** a frame of the canvas: the camera's reset, marks */
    const settle = async () => {
      canvas.commit(true);
      canvas.requestDraw();
      canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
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
      if (c.view === 'nucleic' || c.view === 'near') {
        const unit = s.units.find((u) => (u as { nucleotideElements?: ArrayLike<number> }).nucleotideElements?.length);
        expect(unit, c.name).toBeDefined();
        Vec3.copy(center, unit!.boundary.sphere.center);
        radius = unit!.boundary.sphere.radius;
        Vec3.set(position, 0.3 * radius, 0.5 * radius, 0.9 * radius);
        if (c.view === 'near') Vec3.scale(position, position, 0.6);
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
            lodTolerance: 0,
            ...(built ? { linearSegments, radialSegments } : { tubeLevel }),
            ...params,
            ...(built ? {} : c.tubeParams),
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

/** the cases by the file they are of: a test each, and one of finer images in the heavy lane */
const Traces: readonly { name: string; file: string; tags?: readonly string[]; cases: readonly Case[] }[] = [
  {
    name: 'draws helices, sheets and coils as the mesh does',
    file: '1crn.cif',
    cases: [
      { name: 'default', coverage: 3.5, shade: 10 },
      // the coils on to the helices' axes, the caps within their spans
      { name: 'round caps', params: { tubularHelices: true, roundCap: true }, coverage: 1, shade: 2.2 },
    ],
  },
  {
    name: "draws the mesh's profiles, sizes, segments, clipping, caps, transparency and marking",
    file: '1crn.cif',
    tags: ['medium'],
    cases: [
      { name: 'close', view: 'close', coverage: 3.5, shade: 8 },
      { name: 'rounded helices', view: 'close', params: { helixProfile: 'rounded' }, coverage: 3.5, shade: 9 },
      { name: 'square helices', view: 'close', params: { helixProfile: 'square' }, coverage: 3.5, shade: 8 },
      // a grid with a rectangle's corners once a side: no shade between two sides
      {
        name: 'square helices, 4 along, 8 around',
        view: 'close',
        params: { helixProfile: 'square' },
        segments: [4, 8, 2],
        coverage: 3.5,
        shade: 5.3,
      },
      // (a line of wrong shade along a flat ellipse's edge is less than the two grids differ: held by the same
      // triangles in `webgpu-tube-levels.test.ts`, `ellipse`)
      { name: '4 along, 8 around', view: 'close', segments: [4, 8, 2], coverage: 3, shade: 6 },
      { name: 'sizes', params: { sizeFactor: 0.35, aspectRatio: 3, arrowFactor: 0 }, coverage: 2, shade: 8 },
      { name: '16 along, 32 around', view: 'close', segments: [16, 32, 0], coverage: 4, shade: 9 },
      // four around the plank of the mesh's four radial segments, its sides by their faces
      { name: '2 along, 4 around', segments: [2, 4, 3], coverage: 6, shade: 20 },
      { name: '1 along, 2 around', segments: [1, 2, 4], coverage: 3, shade: 18 },
      // a flat strip's back is not seen over its front (a mesh's level of two around draws none)
      {
        name: '1 along, 2 around, both sides',
        segments: [1, 2, 4],
        tubeParams: { doubleSided: true },
        coverage: 3,
        shade: 18,
      },
      {
        name: '1 along, 2 around, both sides, transparent',
        segments: [1, 2, 4],
        params: { alpha: 0.5, transparentBackfaces: 'on' },
        tubeParams: { doubleSided: true },
        coverage: 3,
        shade: 18,
      },
      { name: '4 around, both sides', segments: [2, 4, 3], params: { doubleSided: true }, coverage: 6, shade: 20 },
      // (a gap between a coil and a helix is a percent)
      { name: 'tubular helices', params: { tubularHelices: true }, coverage: 1, shade: 2.5 },
      { name: 'tubular helices, close', view: 'close', params: { tubularHelices: true }, coverage: 0.8, shade: 2 },
      {
        name: 'round caps',
        view: 'close',
        params: { tubularHelices: true, roundCap: true },
        coverage: 0.8,
        shade: 2,
      },
      { name: 'transparent', params: { alpha: 0.5 }, coverage: 3.5, shade: 6.5 },
      { name: 'clipped', params: { clip: 'plane' }, coverage: 4, shade: 13 },
      // the inside of what is cut: the interior's color
      { name: 'cut open', view: 'close', params: { clip: 'front', doubleSided: true }, coverage: 4.5, shade: 8 },
      { name: 'flat', view: 'close', params: { flatShaded: true }, coverage: 3, shade: 8 },
      { name: 'flipped', view: 'close', params: { flipSided: true }, coverage: 3, shade: 6 },
      { name: 'flat, flipped', view: 'close', params: { flatShaded: true, flipSided: true }, coverage: 3, shade: 6 },
      {
        name: 'cut open, flat, flipped',
        view: 'close',
        params: { clip: 'front', doubleSided: true, flatShaded: true, flipSided: true },
        coverage: 4.5,
        shade: 8,
      },
      {
        name: 'capped, flipped',
        view: 'close',
        params: { clip: 'front', solidInterior: true, flipSided: true },
        coverage: 4.5,
        shade: 7,
      },
      { name: 'marked', mark: true, coverage: 3, shade: 13 },
      // a solid interior: the cut closed by caps, the stencil's as a mesh's
      {
        name: 'capped',
        params: { clip: 'front', solidInterior: true, tubularHelices: true },
        coverage: 1,
        shade: 2,
      },
      {
        name: 'capped, close',
        view: 'close',
        params: { clip: 'front', solidInterior: true },
        coverage: 4.5,
        shade: 8,
      },
      {
        name: 'capped, levels by the distance',
        params: { clip: 'front', solidInterior: true, tubularHelices: true, lodTolerance: 0.5 },
        coverage: 1,
        shade: 2,
      },
      // the mesh's levels flipped, its flat one too
      { name: 'flipped, levels by the distance', params: { flipSided: true, lodTolerance: 4 }, coverage: 6, shade: 20 },
      // culled on the GPU: a record a chain and level, by the level's grid
      { name: 'culled on the GPU', params: { gpuCulling: true, lodTolerance: 0.5 }, coverage: 3.5, shade: 10 },
      {
        name: 'capped, culled on the GPU',
        params: { gpuCulling: true, clip: 'front', solidInterior: true, tubularHelices: true, lodTolerance: 0.5 },
        coverage: 1,
        shade: 2,
      },
    ],
  },
  {
    name: 'draws nucleic strands as the mesh does',
    file: '1tup.bcif',
    tags: ['medium'],
    cases: [
      { name: 'default', coverage: 1.5, shade: 5 },
      { name: 'nucleic', view: 'nucleic', coverage: 1.2, shade: 5 },
      // the coarser grids of a flat-sided profile: its faces, no shade between two of them
      { name: 'nucleic, 8 along, 16 around, near', view: 'near', segments: [8, 16, 1], coverage: 1.5, shade: 5 },
      { name: 'nucleic, 4 along, 8 around, near', view: 'near', segments: [4, 8, 2], coverage: 1.7, shade: 5.7 },
      { name: 'elliptical', view: 'nucleic', params: { nucleicProfile: 'elliptical' }, coverage: 1.2, shade: 5 },
      { name: 'chains clipped whole', params: { clip: 'chains' }, coverage: 1.5, shade: 5 },
    ],
  },
  {
    name: 'draws a long chain, made in pieces, as the mesh does',
    file: 'AF-P04637-F1-model_v6.bcif',
    tags: ['medium'],
    cases: [
      { name: 'default', coverage: 1.5, shade: 6 },
      { name: 'close', view: 'close', coverage: 2, shade: 7 },
      { name: 'capped', params: { clip: 'front', solidInterior: true }, coverage: 2, shade: 7 },
    ],
  },
  {
    name: 'draws coarse chains as the mesh does',
    file: 'ihm-coarse-8zzh.cif',
    tags: ['medium'],
    cases: [{ name: 'default', coverage: 1, shade: 3 }],
  },
];

describe.skipIf(!WebGPU.module)('a polymer trace drawn from its control points against the built mesh', () => {
  for (const { name, file, cases, tags } of Traces) {
    it(name, { tags: [...(tags ?? [])] }, () => expectParity(file, cases));
    // what covers a part of a pixel, too: a gap between two pieces, an edge off by less than one
    it(`${name}: 16 samples an image`, { tags: ['heavy'] }, () => expectParity(file, cases, true));
  }
});
