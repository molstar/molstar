/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import fs from 'node:fs';
import path from 'node:path';
import { now } from '@molstar/core/util/now';
import { describe, expect, it } from 'vitest';
import { SortedArray } from '@molstar/core/data/int';
import { Vec2, Vec3 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util/value-cell';
import { MarkerAction } from '@molstar/core/util/marker-action';
import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';
import { getMergedMembers, isMergedRenderObject } from '@molstar/graphics/gl/render-object';
import { getTubeListLevels, getTubeWidthScale } from '@molstar/graphics/gl/quad-indices';
import type { Representation } from '@molstar/graphics/repr/representation';
import { DefaultQualityThresholds } from '@molstar/graphics/repr/util';
import { type Structure, StructureElement, StructureProperties } from '@molstar/model/model/structure';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin, warmImagePass } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const Size = 128;
const Crambin = fs.readFileSync(path.resolve(import.meta.dirname, '../../../../../data/examples/1crn.cif'), 'utf8');

/** Crambin's trace as a tube drawn from its control points, at each of `levels`; `marks`: picked and marked too */
async function expectTube(levels: readonly number[], marks: boolean) {
  const errors: string[] = [];
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
  try {
    await plugin.init();
    const canvas = plugin.canvas3d!;
    const device = (canvas.graphics as unknown as { device?: GPUDevice }).device;
    device?.addEventListener('uncapturederror', (e) => errors.push((e as GPUUncapturedErrorEvent).error.message));
    const data = await plugin.builders.data.rawData({ data: Crambin, label: '1crn' });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'mmcif');
    const model = await plugin.builders.structure.createModel(trajectory);
    const structure = await plugin.builders.structure.createStructure(model);
    const { center, radius } = (structure.data as Structure).boundary.sphere;

    let time = now();
    const frame = async () => {
      canvas.commit(true);
      canvas.requestDraw();
      canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
      await canvas.graphics.resources.pending.whenReady();
    };
    const image = async () => {
      await frame();
      // pipelines compile in the background: frames drawn before they are ready skip draws
      await warmImagePass(plugin, { width: Size, height: Size });
      await canvas.graphics.resources.pending.whenReady();
      return Array.from((await plugin.getImageRaw({ width: Size, height: Size })).data);
    };
    /** the pixels that are not the background's (the first pixel's) */
    const covered = (pixels: number[]) => {
      const mask: boolean[] = [];
      for (let i = 0; i < pixels.length; i += 4) {
        mask.push(pixels[i] !== pixels[0] || pixels[i + 1] !== pixels[1] || pixels[i + 2] !== pixels[2]);
      }
      return mask;
    };
    const count = (mask: boolean[]) => mask.reduce((n, m) => n + (m ? 1 : 0), 0);
    const look = () => {
      canvas.camera.setState({
        target: center,
        position: Vec3.add(Vec3(), center, Vec3.create(0, 0, 1.3 * radius)),
        up: Vec3.create(0, 1, 0),
      });
    };

    const cartoon = await plugin.builders.structure.representation.addRepresentation(structure, {
      type: 'cartoon',
      typeParams: {
        visuals: ['polymer-trace'],
        tryUseGpu: true,
        quality: 'custom',
        tubeLevel: levels[0],
        lodTolerance: 0,
      },
    } as never);
    const repr = cartoon.cell!.obj!.data.repr as Representation<Structure>;
    await image();
    look();

    const object = repr.renderObjects.find((o) => o.type === 'tubes')!;
    expect(object).toBeDefined();
    // a control point a residue, no vertices of its own
    expect(object.values.tTube.ref.value.array.length).toBe(46 * 12);

    const masks: boolean[][] = [];
    for (const level of levels) {
      if (level !== levels[0]) {
        // a level by its indices alone: no geometry made
        const version = object.values.tTube.ref.version;
        await plugin
          .build()
          .to(cartoon.ref)
          .update((old: { type: { params: { tubeLevel: number } } }) => {
            old.type.params.tubeLevel = level;
          })
          .commit();
        expect(object.values.tTube.ref.version).toBe(version);
      }
      const mask = covered(await image());
      masks.push(mask);
      // a tube across the canvas
      expect(count(mask)).toBeGreaterThan(Size * Size * 0.03);
      expect(count(mask)).toBeLessThan(Size * Size * 0.6);
    }
    // a coarser level covers about what the finest does (a grid of half the segments, the same curve)
    for (let i = 1; i < masks.length; ++i) {
      let differing = 0;
      for (let k = 0; k < masks[0].length; ++k) if (masks[0][k] !== masks[i][k]) differing += 1;
      // the far level's strips: chords of four residues, as wide as the profiles' mean
      expect(differing / count(masks[0])).toBeLessThan(levels[i] < 4 ? 0.15 : levels[i] === 4 ? 0.6 : 0.9);
      // another grid
      if (levels[i] === 4) expect(differing).toBeGreaterThan(0);
    }

    if (marks) {
      const pixelRatio = canvas.graphics.pixelRatio;
      const residues = new Set<number>();
      const last = masks[masks.length - 1];
      for (let y = 4; y < Size; y += 4) {
        for (let x = 4; x < Size; x += 4) {
          if (!last[y * Size + x]) continue;
          await frame();
          const pick = await canvas.asyncIdentify(Vec2.create(x / pixelRatio, y / pixelRatio))?.wait();
          const { loci } = canvas.getLoci(pick?.id);
          if (!StructureElement.Loci.is(loci) || StructureElement.Loci.isEmpty(loci)) continue;
          residues.add(StructureProperties.residue.label_seq_id(StructureElement.Loci.getFirstLocation(loci)!));
        }
      }
      // residues along the tube
      expect(residues.size).toBeGreaterThan(5);
      for (const r of residues) expect(r >= 1 && r <= 46).toBe(true);

      const s = structure.data as Structure;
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
      const before = await image();
      canvas.mark({ loci: StructureElement.Loci(s, elements), repr }, MarkerAction.Select);
      const marked = await image();
      let changed = 0;
      for (let i = 0; i < before.length; ++i) if (before[i] !== marked[i]) changed += 1;
      expect(changed).toBeGreaterThan(100);
    }
    expect(errors).toEqual([]);
  } finally {
    plugin.dispose();
  }
}

const P53 = new Uint8Array(
  fs.readFileSync(path.resolve(import.meta.dirname, '../../../../../data/examples/1tup.bcif')),
);

/**
 * A structure (`source`) with levels of detail by the distance: seen from where all of it is in list level `j`'s range
 * (each of `lists`, of the grids from `finest` on), the image is the trace drawn at that level's grid alone (at its width scale); and seen from among its chains
 * (`mixed`), near ones are drawn finer than far ones
 */
async function expectLevelsByDistance(
  source: string | Uint8Array,
  tolerance: number,
  lists: readonly number[],
  mixed: boolean,
  finest = 0,
) {
  // the grids by the distance from the finest drawn on
  const TubeListLevels = getTubeListLevels(finest);
  const errors: string[] = [];
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
  try {
    await plugin.init();
    const canvas = plugin.canvas3d!;
    const device = (canvas.graphics as unknown as { device?: GPUDevice }).device;
    device?.addEventListener('uncapturederror', (e) => errors.push((e as GPUUncapturedErrorEvent).error.message));
    // by distance (orthographic: one level for all, by the zoom)
    canvas.setProps({ camera: { ...canvas.props.camera, mode: 'perspective' } });
    const data = await plugin.builders.data.rawData({ data: source, label: 'structure' });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'mmcif');
    const model = await plugin.builders.structure.createModel(trajectory);
    const structure = await plugin.builders.structure.createStructure(model);
    const bounds = (structure.data as Structure).boundary.sphere;
    const center = Vec3.clone(bounds.center);
    let radius = bounds.radius;

    let time = now();
    const image = async () => {
      canvas.commit(true);
      canvas.requestDraw();
      canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
      await canvas.graphics.resources.pending.whenReady();
      await warmImagePass(plugin, { width: Size, height: Size });
      await canvas.graphics.resources.pending.whenReady();
      return Array.from((await plugin.getImageRaw({ width: Size, height: Size })).data);
    };
    const add = async (typeParams: object) => {
      const cartoon = await plugin.builders.structure.representation.addRepresentation(structure, {
        type: 'cartoon',
        typeParams: {
          visuals: ['polymer-trace'],
          tryUseGpu: true,
          quality: 'custom',
          tubeLevel: finest,
          lodTolerance: 0,
          ...typeParams,
        },
      } as never);
      // the camera's reset to what is added, before it is set
      await image();
      return { ref: cartoon.ref, repr: cartoon.cell!.obj!.data.repr as Representation<Structure> };
    };
    const remove = (ref: string) => plugin.build().delete(ref).commit();
    const look = (position: Vec3) => {
      canvas.camera.setState({
        target: center,
        position: Vec3.add(Vec3(), center, position),
        up: Vec3.create(0, 1, 0),
      });
    };
    const differing = (a: number[], b: number[]) => {
      let n = 0;
      for (let i = 0; i < a.length; i += 4) if (a[i] !== b[i] || a[i + 1] !== b[i + 1] || a[i + 2] !== b[i + 2]) n += 1;
      return n;
    };

    const leveled = await add({ lodTolerance: tolerance });
    const object = leveled.repr.renderObjects.find((o) => o.type === 'tubes')!;
    // one object of the chains, each a member with its levels
    expect(isMergedRenderObject(object)).toBe(true);
    const members = getMergedMembers(object);
    if (mixed) expect(members.length).toBeGreaterThan(2);
    // one chain: its own bounds (out by the profile), the nearest point of which a level is by
    if (members.length === 1) {
      const sphere = members[0].values.boundingSphere.ref.value;
      Vec3.copy(center, sphere.center);
      radius = sphere.radius;
    }
    const ranges = members[0].values.lodLevels!.ref.value as LodLevelsValue;
    expect(ranges.length).toBe(TubeListLevels.length);
    // the Å a CSS pixel covers at a distance of 1
    const pixel = (2 * Math.tan(canvas.camera.state.fov / 2)) / (Size / canvas.graphics.pixelRatio);
    // a level by the nearest point of a chain's bounds (the structure's hold them): from the middle of its range, short
    // of the band at its end where two levels are drawn
    const distances = Array.from(ranges, (r) => {
      const start = r[0] / pixel;
      return Number.isFinite(r[1]) ? (start + (r[1] * 0.85) / pixel) / 2 : start * 1.3;
    });
    // at the structure's side: in the bounds of the chains there, away from the others'
    const within = Vec3.create(radius * 0.9, 0, 0);

    const seen: number[][] = [];
    for (const j of lists) {
      look(Vec3.create(0, 0, radius + distances[j]));
      seen.push(await image());
    }
    const mixedImage = mixed ? (look(within), await image()) : undefined;
    // a level whose width scale is not 1 drawn alone at its grid and scale: the leveled object's members with that
    // level's range from 0 on, the others' empty
    const forced = new Map<number, number[]>();
    for (const j of lists) {
      if (getTubeWidthScale(TubeListLevels[j], TubeListLevels[0]) === 1) continue;
      const kept = members.map((m) => m.values.lodLevels!.ref.value as LodLevelsValue);
      for (const [k, m] of members.entries()) {
        const value = Object.assign(
          kept[k].map((l, i) => (i === j ? [0, Infinity, ...l.slice(2)] : [0, 0, ...l.slice(2)])),
          { pixelSize: kept[k].pixelSize, ranges: kept[k].ranges, fade: 0 },
        ) as unknown as LodLevelsValue;
        ValueCell.update(m.values.lodLevels!, value);
      }
      look(Vec3.create(0, 0, radius + distances[j]));
      forced.set(j, await image());
      for (const [k, m] of members.entries()) ValueCell.update(m.values.lodLevels!, kept[k]);
    }
    await remove(leveled.ref);

    // each against the trace at its grid, no levels by the distance
    const byHand = await add({ lodTolerance: 0, tubeLevel: TubeListLevels[lists[0]] });
    for (let i = 0; i < lists.length; ++i) {
      const j = lists[i];
      if (i > 0) {
        await plugin
          .build()
          .to(byHand.ref)
          .update((old: { type: { params: { tubeLevel: number } } }) => {
            old.type.params.tubeLevel = TubeListLevels[j];
          })
          .commit();
      }
      look(Vec3.create(0, 0, radius + distances[j]));
      const hand = await image();
      // at its grid; a coarser grid's round profiles as wide as the finest's on average (its width scale): the grid
      // drawn alone at that scale
      expect(differing(seen[i], forced.get(j) ?? hand), `list level ${j}`).toBe(0);
      if (forced.has(j)) expect(differing(forced.get(j)!, hand), `list level ${j}, scaled`).toBeGreaterThan(0);
    }
    if (mixedImage) {
      // from among the chains: neither the finest nor the coarsest grid for all
      const pure: number[][] = [];
      for (const level of [TubeListLevels[0], TubeListLevels[TubeListLevels.length - 1]]) {
        await plugin
          .build()
          .to(byHand.ref)
          .update((old: { type: { params: { tubeLevel: number } } }) => {
            old.type.params.tubeLevel = level;
          })
          .commit();
        look(within);
        pure.push(await image());
      }
      const fine = differing(mixedImage, pure[0]);
      const coarse = differing(mixedImage, pure[1]);
      expect(fine).toBeGreaterThan(0);
      expect(coarse).toBeGreaterThan(0);
    }
    expect(errors).toEqual([]);
  } finally {
    plugin.dispose();
  }
}

/**
 * A cartoon with its default visuals (1tup: the trace, nucleotide rings) switched to the trace drawn from control
 * points and back (`tryUseGpu`): tube objects in place of the trace's mesh, about the same image, the mesh's again
 */
async function expectSwitched() {
  const errors: string[] = [];
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
  try {
    await plugin.init();
    const canvas = plugin.canvas3d!;
    const device = (canvas.graphics as unknown as { device?: GPUDevice }).device;
    device?.addEventListener('uncapturederror', (e) => errors.push((e as GPUUncapturedErrorEvent).error.message));
    const data = await plugin.builders.data.rawData({ data: P53, label: '1tup' });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'mmcif');
    const model = await plugin.builders.structure.createModel(trajectory);
    const structure = await plugin.builders.structure.createStructure(model);
    let time = now();
    /** a frame of the canvas and one of the image pass, for what they make (the camera's reset, the pipelines) */
    const settle = async () => {
      canvas.commit(true);
      canvas.requestDraw();
      canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
      await canvas.graphics.resources.pending.whenReady();
      await warmImagePass(plugin, { width: Size, height: Size });
      await canvas.graphics.resources.pending.whenReady();
    };
    const image = async () => {
      await settle();
      return Array.from((await plugin.getImageRaw({ width: Size, height: Size })).data);
    };
    const cartoon = await plugin.builders.structure.representation.addRepresentation(structure, {
      type: 'cartoon',
      typeParams: { lodTolerance: 0 },
    } as never);
    const repr = cartoon.cell!.obj!.data.repr as Representation<Structure>;
    const kinds = () =>
      new Set(repr.renderObjects.map((o) => (isMergedRenderObject(o) ? getMergedMembers(o)[0].type : o.type)));
    const set = (tryUseGpu: boolean) =>
      plugin
        .build()
        .to(cartoon.ref)
        .update((old: { type: { params: object } }) => ({
          ...old,
          type: { ...old.type, params: { ...old.type.params, tryUseGpu } },
        }))
        .commit();
    const covered = (pixels: number[]) => {
      const mask: boolean[] = [];
      for (let i = 0; i < pixels.length; i += 4) {
        mask.push(pixels[i] !== pixels[0] || pixels[i + 1] !== pixels[1] || pixels[i + 2] !== pixels[2]);
      }
      return mask;
    };
    const apart = (a: number[], b: number[]) => {
      const [m, n] = [covered(a), covered(b)];
      let count = 0;
      let differing = 0;
      for (let i = 0; i < m.length; ++i) {
        if (m[i]) count += 1;
        if (m[i] !== n[i]) differing += 1;
      }
      // a cartoon across the canvas
      expect(count).toBeGreaterThan(Size * Size * 0.03);
      return differing / count;
    };

    const { center, radius } = (structure.data as Structure).boundary.sphere;
    /** the image from one place, as deep (the camera is reset to what an update draws, and keeps the widest's depth) */
    const look = async () => {
      await settle();
      canvas.camera.setState({
        target: center,
        position: Vec3.add(Vec3(), center, Vec3.create(0, 0, 1.3 * radius)),
        up: Vec3.create(0, 1, 0),
        // (short of the whole scene: a depth of one's own, which no commit follows)
        radius: 0.9 * radius,
      });
      return image();
    };

    // by default from its control points; off: meshes alone
    expect(kinds().has('tubes')).toBe(true);
    await set(false);
    const mesh = await look();
    expect(kinds().has('tubes')).toBe(false);
    expect(kinds().has('mesh')).toBe(true);
    await set(true);
    const tube = await look();
    // the trace's control points, the nucleotide rings' meshes still
    expect(kinds().has('tubes')).toBe(true);
    expect(kinds().has('mesh')).toBe(true);
    expect(apart(mesh, tube)).toBeLessThan(0.08);
    expect(tube).not.toEqual(mesh);
    // wiggled as the mesh is (its control points): another image of about the same cover, and back
    const wiggle = (wiggleAmplitude: number) =>
      plugin
        .build()
        .to(cartoon.ref)
        .update((old: { type: { params: { animation: object } } }) => ({
          ...old,
          type: {
            ...old.type,
            params: { ...old.type.params, animation: { ...old.type.params.animation, wiggleAmplitude } },
          },
        }))
        .commit();
    await wiggle(1.5);
    const wiggled = await look();
    expect(kinds().has('tubes')).toBe(true);
    expect(apart(tube, wiggled)).toBeGreaterThan(0.02);
    expect(apart(tube, wiggled)).toBeLessThan(0.6);
    await wiggle(0);
    expect(apart(tube, await look())).toBe(0);

    // a structure of the lowest quality by its size: with levels by the distance as fine as a medium one up close
    const update = (params: object) =>
      plugin
        .build()
        .to(cartoon.ref)
        .update((old: { type: { params: object } }) => ({
          ...old,
          type: { ...old.type, params: { ...old.type.params, ...params } },
        }))
        .commit();
    const finest = () => {
      const tubes = repr.renderObjects.find((o) => (o.type as string) === 'tubes')!;
      return (tubes.values as unknown as { itemLevel: ValueCell<number> }).itemLevel.ref.value;
    };
    expect(finest()).toBe(0);
    const thresholds = { ...DefaultQualityThresholds };
    try {
      DefaultQualityThresholds.lowestElementCount = 0;
      await update({ lodTolerance: 0, sizeFactor: 0.21 });
      expect(finest()).toBe(3);
      await update({ lodTolerance: 4, sizeFactor: 0.2 });
      expect(finest()).toBe(0);
    } finally {
      Object.assign(DefaultQualityThresholds, thresholds);
    }
    await update({ lodTolerance: 0 });
    await set(false);
    expect(kinds().has('tubes')).toBe(false);
    expect(await look()).toEqual(mesh);
    expect(errors).toEqual([]);
  } finally {
    plugin.dispose();
  }
}

describe.skipIf(!WebGPU.module)('a polymer trace as a tube drawn from its control points', () => {
  it('draws its finest grid', async () => {
    await expectTube([0], false);
  });

  it('draws each level by its indices alone, picked and marked by its residues', { tags: ['medium'] }, async () => {
    await expectTube([0, 1, 2, 3, 4, 5], true);
  });

  it('draws a chain at the level of its distance, as that level drawn alone', { tags: ['medium'] }, async () => {
    // the last the far level's strips; a tolerance its range starts at within the camera's reach
    await expectLevelsByDistance(Crambin, 4, [0, 1, 2, 3], false);
  });

  it('draws the levels from the finest of its quality on', { tags: ['medium'] }, async () => {
    await expectLevelsByDistance(Crambin, 4, [0, 1, 2, 3], false, 1);
    await expectLevelsByDistance(Crambin, 2, [0, 1], false, 3);
  });

  it('is the cartoon trace with `tryUseGpu`, switched to and back', { tags: ['medium'] }, async () => {
    await expectSwitched();
  });

  it('draws near chains finer than far ones, one object of them', { tags: ['medium'] }, async () => {
    // a high tolerance: the finest level's range short of the structure
    await expectLevelsByDistance(P53, 4, [3], true);
  });
});
