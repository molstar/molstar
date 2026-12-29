/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import fs from 'node:fs';
import path from 'node:path';
import { now } from '@molstar/core/util/now';
import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { SortedArray } from '@molstar/core/data/int';
import { Vec2, Vec3 } from '@molstar/core/math/linear-algebra';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { ImagePass, ImageWaitTimes } from '@molstar/graphics/canvas3d/passes/image';
import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';
import type { Representation } from '@molstar/graphics/repr/representation';
import { DefaultQualityThresholds } from '@molstar/graphics/repr/util';
import { MeshLevelsOnDemand } from '@molstar/graphics/repr/structure/units-visual';
import {
  DefaultPolymerTraceMeshProps,
  getPolymerTraceLevelSegments,
} from '@molstar/graphics/repr/structure/visual/polymer-trace-mesh';
import { type Structure, StructureElement, StructureProperties } from '@molstar/model/model/structure';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

// a small structure's levels made as a view wants them too
const { minResidues } = MeshLevelsOnDemand;
beforeAll(() => {
  MeshLevelsOnDemand.minResidues = 0;
});
afterAll(() => {
  MeshLevelsOnDemand.minResidues = minResidues;
});

const Size = 64;
const Tolerance = 2;
/** the built mesh's (levels of the trace drawn from control points: `webgpu-polymer-trace-tube.test.ts`) */
const Finest = { quality: 'custom', linearSegments: 8, radialSegments: 16, tryUseGpu: false } as const;

const Crambin = fs.readFileSync(path.resolve(import.meta.dirname, '../../../../../data/examples/1crn.cif'), 'utf8');

/**
 * A cartoon with levels of detail, seen from where each of `levels` is drawn, is the cartoon built at that level's
 * segments alone: the image, and with `marks` at the coarsest level (where `levels` has it) what is picked and marked.
 * `onDemand`: the levels finer than the coarsest made as a view wants them. `doubleSided`: the one with levels drawn
 * double sided, the ones built not (of `levels` of ribbons: their back faces not drawn either way)
 */
async function expectLevelsAsBuilt(levels: readonly number[], marks: boolean, onDemand = false, doubleSided = false) {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
  try {
    await plugin.init();
    const canvas = plugin.canvas3d!;
    // by distance (orthographic: one level for all, by the zoom)
    canvas.setProps({ camera: { ...canvas.props.camera, mode: 'perspective' } });
    const data = await plugin.builders.data.rawData({ data: Crambin, label: '1crn' });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'mmcif');
    const model = await plugin.builders.structure.createModel(trajectory);
    const structure = await plugin.builders.structure.createStructure(model);
    const { center, radius } = (structure.data as Structure).boundary.sphere;

    let time = now();
    const image = async () => {
      // marks are resolved by the canvas's frame
      canvas.commit(true);
      canvas.requestDraw();
      canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
      if (onDemand) {
        // the levels the frame's view wanted made in turns between frames, then drawn
        for (let k = 0; k < 4; ++k) {
          await new Promise((resolve) => setImmediate(resolve));
          canvas.commit(true);
          canvas.requestDraw();
          canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
        }
      }
      // pipelines compile in the background: frames drawn before they are ready skip draws
      await plugin.getImageRaw({ width: Size, height: Size });
      await canvas.graphics.resources.pending.whenReady();
      return Array.from((await plugin.getImageRaw({ width: Size, height: Size })).data);
    };
    const add = async (typeParams: object) => {
      const cartoon = await plugin.builders.structure.representation.addRepresentation(structure, {
        type: 'cartoon',
        typeParams: { ...Finest, lodTolerance: 0, ...typeParams },
      } as never);
      const repr = cartoon.cell!.obj!.data.repr as Representation<Structure>;
      // as made, before a view of it
      const vertexCount = repr.renderObjects.find((o) => o.type === 'mesh')?.values.uVertexCount.ref.value ?? 0;
      // the camera's reset to what is added, before it is set
      await image();
      return { ref: cartoon.ref, repr, vertexCount };
    };
    const remove = (ref: string) => plugin.build().delete(ref).commit();

    /** the camera at `distance` of the structure's bounds, along z */
    const look = (distance: number) => {
      canvas.camera.setState({
        target: center,
        position: Vec3.add(Vec3(), center, Vec3.create(0, 0, radius + distance)),
        up: Vec3.create(0, 1, 0),
      });
    };
    /** the residues picked over a grid of the canvas's middle ('none' beside the cartoon) */
    const picks = async () => {
      const residues: string[] = [];
      const pixelRatio = canvas.graphics.pixelRatio;
      for (let y = 25; y < 40; y += 2) {
        for (let x = 25; x < 40; x += 2) {
          canvas.commit(true);
          canvas.requestDraw();
          canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
          await canvas.graphics.resources.pending.whenReady();
          const pick = await canvas.asyncIdentify(Vec2.create(x / pixelRatio, y / pixelRatio))?.wait();
          const { loci } = canvas.getLoci(pick?.id);
          if (!StructureElement.Loci.is(loci)) {
            residues.push('none');
            continue;
          }
          const location = StructureElement.Loci.getFirstLocation(loci)!;
          residues.push(String(StructureProperties.residue.label_seq_id(location)));
        }
      }
      return residues;
    };
    /** residues 10 to 30 of `repr` selected, or not */
    const select = (repr: Representation<Structure>, action: MarkerAction) => {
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
      const some = StructureElement.Loci(s, elements);
      canvas.mark({ loci: some, repr }, action);
    };

    // with levels: seen from the middle of each level's range (the Å a pixel covers at the bounds' nearest point)
    const leveled = await add({ lodTolerance: Tolerance, lodOnDemand: onDemand, doubleSided });
    const getMesh = () =>
      leveled.repr.renderObjects.find(
        (o) => o.type === 'mesh' && (o.values.lodLevels.ref.value as LodLevelsValue).length > 0,
      )!;
    const ranges = getMesh().values.lodLevels.ref.value as LodLevelsValue;
    expect(ranges.length).toBe(4);
    // made as wanted: the coarsest level alone at first, every level once the camera's reset view (near) was drawn
    const allVertices = getMesh().values.uVertexCount.ref.value;
    if (onDemand) expect(leveled.vertexCount).toBeLessThan(allVertices / 10);
    else expect(leveled.vertexCount).toBe(allVertices);
    // the Å a CSS pixel covers at a distance of 1
    const pixel = (2 * Math.tan(canvas.camera.state.fov / 2)) / (Size / canvas.graphics.pixelRatio);
    const distances = Array.from(ranges, (r) => (Number.isFinite(r[1]) ? (r[0] + r[1]) / 2 : r[0] * 1.5) / pixel);
    const coarsest = ranges.length - 1;

    const expected: { level: number; image: number[]; picks?: string[]; marked?: number[] }[] = [];
    for (const level of levels) {
      look(distances[level]);
      const e: (typeof expected)[0] = { level, image: await image() };
      if (marks && level === coarsest) {
        e.picks = await picks();
        select(leveled.repr, MarkerAction.Select);
        e.marked = await image();
        select(leveled.repr, MarkerAction.Deselect);
      }
      expected.push(e);
    }
    await remove(leveled.ref);

    // each against the cartoon built at its segments, without levels
    const images = new Set<string>();
    for (const e of expected) {
      const built = await add(getPolymerTraceLevelSegments({ ...DefaultPolymerTraceMeshProps, ...Finest }, e.level));
      look(distances[e.level]);
      const builtImage = await image();
      expect(e.image, `level ${e.level}`).toEqual(builtImage);
      images.add(builtImage.join());
      if (e.picks && e.marked) {
        const builtPicks = await picks();
        expect(builtPicks.filter((p) => p !== 'none').length).toBeGreaterThan(3);
        // of more than one residue (the pick buffer is coarser than the canvas: few texels on a cartoon far off)
        expect(new Set(builtPicks).size).toBeGreaterThan(2);
        expect(e.picks, `picks at level ${e.level}`).toEqual(builtPicks);
        select(built.repr, MarkerAction.Select);
        const builtMarked = await image();
        expect(builtMarked).not.toEqual(builtImage);
        expect(e.marked, `marked at level ${e.level}`).toEqual(builtMarked);
      }
      await remove(built.ref);
    }
    expect(images.size).toBe(levels.length);
    expect(canvas.graphics.takeErrors?.() ?? []).toEqual([]);
  } finally {
    plugin.dispose();
  }
}

const P53 = new Uint8Array(
  fs.readFileSync(path.resolve(import.meta.dirname, '../../../../../data/examples/1tup.bcif')),
);

/**
 * A cartoon of several chains with its levels made as views want them draws, once they are made, as the one with
 * every level made at first: from near, from the side and from far, each view after the one before
 */
async function expectOnDemandAsMade(gpuCulling: 'on' | 'off') {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
  try {
    await plugin.init();
    const canvas = plugin.canvas3d!;
    canvas.setProps({ camera: { ...canvas.props.camera, mode: 'perspective' } });
    const data = await plugin.builders.data.rawData({ data: P53, label: '1tup' });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'mmcif');
    const model = await plugin.builders.structure.createModel(trajectory);
    const structure = await plugin.builders.structure.createStructure(model);
    const { center, radius } = (structure.data as Structure).boundary.sphere;

    let time = now();
    const frame = () => {
      canvas.commit(true);
      canvas.requestDraw();
      canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
    };
    const getVertexCount = (repr: Representation<Structure>) => {
      let count = 0;
      for (const o of repr.renderObjects) if (o.type === 'mesh') count += o.values.uVertexCount.ref.value;
      return count;
    };
    /** drawn until no level is made any more, then the image */
    const image = async (repr: Representation<Structure>) => {
      for (let quiet = 0, count = -1; quiet < 3; ) {
        frame();
        await new Promise((resolve) => setImmediate(resolve));
        const next = getVertexCount(repr);
        quiet = next === count ? quiet + 1 : 0;
        count = next;
      }
      await plugin.getImageRaw({ width: Size, height: Size });
      await canvas.graphics.resources.pending.whenReady();
      return Array.from((await plugin.getImageRaw({ width: Size, height: Size })).data);
    };
    // from within (few pixels: a level is fine only close by), then from further and from far
    const views = [
      Vec3.create(0, 0, radius * 0.15),
      Vec3.create(radius * 0.3, 0, 0),
      Vec3.create(0, radius * 0.7, radius * 0.7),
      Vec3.create(0, 0, radius * 40),
    ];
    const images = async (onDemand: boolean) => {
      const cartoon = await plugin.builders.structure.representation.addRepresentation(structure, {
        type: 'cartoon',
        typeParams: { ...Finest, lodTolerance: Tolerance, lodOnDemand: onDemand, gpuCulling },
      } as never);
      const repr = cartoon.cell!.obj!.data.repr as Representation<Structure>;
      const made = getVertexCount(repr);
      // the camera's reset to what is added, before it is set
      frame();
      const out: number[][] = [];
      for (const view of views) {
        canvas.camera.setState({ target: center, position: Vec3.add(Vec3(), center, view), up: Vec3.create(0, 1, 0) });
        out.push(await image(repr));
      }
      const count = getVertexCount(repr);
      // its geometry another by an update, from within: the coarsest levels alone again, the finer ones as wanted after
      let remade = 0;
      let refined = 0;
      if (onDemand) {
        canvas.camera.setState({ position: Vec3.add(Vec3(), center, views[0]) });
        await image(repr);
        const near = getVertexCount(repr);
        await plugin
          .build()
          .to(cartoon)
          .update((old: { type: { params: object } }) => ({
            ...old,
            type: { ...old.type, params: { ...old.type.params, radialSegments: 12 } },
          }))
          .commit();
        remade = getVertexCount(repr) / near;
        await image(repr);
        refined = getVertexCount(repr) / near;
      }
      await plugin.build().delete(cartoon.ref).commit();
      return { out, made, count, remade, refined };
    };

    const wanted = await images(true);
    const whole = await images(false);
    // the coarsest levels alone at first, finer ones after the views
    expect(wanted.made).toBeLessThan(whole.made / 10);
    expect(wanted.count).toBeGreaterThan(wanted.made * 2);
    expect(wanted.remade).toBeLessThan(0.5);
    expect(wanted.refined).toBeGreaterThan(wanted.remade * 1.5);
    for (let i = 0; i < views.length; ++i) expect(wanted.out[i], `view ${i}`).toEqual(whole.out[i]);
    expect(new Set(whole.out.map((image) => image.join())).size).toBe(views.length);
    expect(canvas.graphics.takeErrors?.() ?? []).toEqual([]);
  } finally {
    plugin.dispose();
  }
}

/**
 * A cartoon of several chains with its levels made as views want them and little memory to keep: the levels a view
 * left are let go once that is a while ago, what the view draws then is kept, and they are made again where wanted
 */
/**
 * A cartoon whose finer levels are made as a view wants them stays drawn in every frame: while they are made on the
 * way in, and while its props change (its meshes made again)
 */
async function expectDrawnThroughout() {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
  try {
    await plugin.init();
    const canvas = plugin.canvas3d!;
    canvas.setProps({ camera: { ...canvas.props.camera, mode: 'perspective' } });
    const data = await plugin.builders.data.rawData({ data: P53, label: '1tup' });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'mmcif');
    const model = await plugin.builders.structure.createModel(trajectory);
    const structure = await plugin.builders.structure.createStructure(model);
    const { center, radius } = (structure.data as Structure).boundary.sphere;
    const cartoon = await plugin.builders.structure.representation.addRepresentation(structure, {
      type: 'cartoon',
      typeParams: { ...Finest, lodTolerance: Tolerance, lodOnDemand: true },
    } as never);
    const repr = cartoon.cell!.obj!.data.repr as Representation<Structure>;
    expect(repr.renderObjects.some((o) => o.type === 'mesh')).toBe(true);

    let time = now();
    const target = plugin.renderer.canvas3dContext!.passes.draw.drawTarget;
    /** the pixels of the canvas' next frame that are not of the color most are of (the background's) */
    const frame = async () => {
      // what is compiled for a frame: one waiting for it draws nothing, the canvas showing the one before
      await canvas.graphics.resources.pending.whenReady();
      canvas.commit(true);
      canvas.requestDraw();
      canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
      const image = await canvas.graphics.readRenderTarget(target, 0, 0, Size, Size);
      const counts = new Map<number, number>();
      for (let k = 0; k < image.length; k += 4) {
        const c = (image[k] << 16) | (image[k + 1] << 8) | image[k + 2];
        counts.set(c, (counts.get(c) ?? 0) + 1);
      }
      return image.length / 4 - Math.max(...counts.values());
    };
    const frames = async (count: number) => {
      const out: number[] = [];
      for (let k = 0; k < count; ++k) {
        out.push(await frame());
        await new Promise((resolve) => setImmediate(resolve));
      }
      return out;
    };
    const look = (view: Vec3) =>
      canvas.camera.setState({ target: center, position: Vec3.add(Vec3(), center, view), up: Vec3.create(0, 1, 0) });
    const getVertexCount = () => {
      let count = 0;
      for (const o of repr.renderObjects) if (o.type === 'mesh') count += o.values.uVertexCount.ref.value;
      return count;
    };

    await frame();
    look(Vec3.create(0, 0, radius * 40));
    await frames(4);
    const coarse = getVertexCount();
    // on the way in: finer levels made over the frames
    look(Vec3.create(radius * 0.3, 0, 0));
    const approach = await frames(40);
    const settled = approach[approach.length - 1];
    expect(getVertexCount()).toBeGreaterThan(coarse);
    expect(settled).toBeGreaterThan(200);
    expect(Math.min(...approach), `approach ${approach}`).toBeGreaterThan(settled * 0.75);

    // its meshes made again, frames drawn meanwhile
    for (const typeParams of [{ lodTolerance: Tolerance / 2 }, { radialSegments: 8 }, { lodTolerance: 0 }]) {
      let done = false;
      const update = plugin
        .build()
        .to(cartoon.ref)
        .update((old: { type: { params: object } }) => ({
          ...old,
          type: { ...old.type, params: { ...old.type.params, ...typeParams } },
        }))
        .commit()
        .then(() => {
          done = true;
        });
      const during: number[] = [];
      for (let k = 0; k < 400 && !done; ++k) during.push(await frame());
      await update;
      const after = (await frames(20)).pop()!;
      const label = `${JSON.stringify(typeParams)}: ${during} then ${after}`;
      expect(during.length, label).toBeGreaterThan(0);
      expect(Math.min(...during), label).toBeGreaterThan(Math.min(settled, after) * 0.75);
    }
  } finally {
    plugin.dispose();
  }
}

async function expectLevelsLetGo() {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
  try {
    await plugin.init();
    const canvas = plugin.canvas3d!;
    canvas.setProps({ camera: { ...canvas.props.camera, mode: 'perspective' } });
    const data = await plugin.builders.data.rawData({ data: P53, label: '1tup' });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'mmcif');
    const model = await plugin.builders.structure.createModel(trajectory);
    const structure = await plugin.builders.structure.createStructure(model);
    const { center, radius } = (structure.data as Structure).boundary.sphere;

    let time = now();
    const frame = () => {
      canvas.commit(true);
      canvas.requestDraw();
      canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
    };
    const getVertexCount = (repr: Representation<Structure>) => {
      let count = 0;
      for (const o of repr.renderObjects) if (o.type === 'mesh') count += o.values.uVertexCount.ref.value;
      return count;
    };
    const getDrawCount = (repr: Representation<Structure>) => {
      let count = 0;
      for (const o of repr.renderObjects) {
        const members = (o as { merged?: { records: { drawCount: { ref: { value: number } } }[] } }).merged?.records;
        for (const m of members ?? []) count += m.drawCount.ref.value;
      }
      return count;
    };
    /** drawn until its geometry stands for `wait` ms, then the image */
    const image = async (repr: Representation<Structure>, wait = 0) => {
      for (let quiet = 0, count = -1, since = now(); quiet < 3 || now() - since < wait; ) {
        frame();
        await new Promise((resolve) => setImmediate(resolve));
        const next = getDrawCount(repr);
        if (next !== count) since = now();
        quiet = next === count ? quiet + 1 : 0;
        count = next;
      }
      await plugin.getImageRaw({ width: Size, height: Size });
      await canvas.graphics.resources.pending.whenReady();
      return Array.from((await plugin.getImageRaw({ width: Size, height: Size })).data);
    };
    const near = Vec3.create(0, 0, radius * 0.15);
    const far = Vec3.create(0, 0, radius * 40);
    const look = (view: Vec3) =>
      canvas.camera.setState({ target: center, position: Vec3.add(Vec3(), center, view), up: Vec3.create(0, 1, 0) });
    const run = async (lodMemory: number) => {
      const cartoon = await plugin.builders.structure.representation.addRepresentation(structure, {
        type: 'cartoon',
        typeParams: { ...Finest, lodTolerance: Tolerance, lodOnDemand: true, lodMemory, gpuCulling: 'off' },
      } as never);
      const repr = cartoon.cell!.obj!.data.repr as Representation<Structure>;
      frame();
      const coarsest = getDrawCount(repr);
      look(near);
      const nearImage = await image(repr);
      const fine = getDrawCount(repr);
      // off, and for a while: no level of the near view needed
      look(far);
      const farImage = await image(repr, 1500);
      const left = getDrawCount(repr);
      const room = getVertexCount(repr);
      look(near);
      const again = await image(repr);
      const result = { coarsest, fine, left, nearImage, farImage, again, remade: getDrawCount(repr), room };
      await plugin.build().delete(cartoon.ref).commit();
      return result;
    };

    // all kept
    const kept = await run(0);
    expect(kept.fine).toBeGreaterThan(kept.coarsest * 2);
    expect(kept.left).toBe(kept.fine);
    // about none: the coarsest levels alone once off and the arrays theirs (laid out whole: most was unused), the same
    // images, the levels made again where wanted
    const let_ = await run(0.01);
    expect(let_.fine).toBe(kept.fine);
    expect(let_.left).toBe(let_.coarsest);
    expect(let_.remade).toBe(let_.fine);
    expect(let_.room).toBeLessThan(kept.room / 4);
    expect(let_.nearImage).toEqual(kept.nearImage);
    expect(let_.farImage).toEqual(kept.farImage);
    expect(let_.again).toEqual(kept.nearImage);
    expect(canvas.graphics.takeErrors?.() ?? []).toEqual([]);
  } finally {
    plugin.dispose();
  }
}

/**
 * An image taken as soon as the view moved near, no frame drawn since, waits for the levels its view wants made
 * (`ImageWaitTimes`): as the image of the cartoon with every level made at first; without the wait, not
 */
async function expectImageWaits(gpuCulling: 'on' | 'off') {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
  const levelsMs = ImageWaitTimes.levelsMs;
  try {
    await plugin.init();
    const canvas = plugin.canvas3d!;
    canvas.setProps({ camera: { ...canvas.props.camera, mode: 'perspective' } });
    const data = await plugin.builders.data.rawData({ data: P53, label: '1tup' });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'mmcif');
    const model = await plugin.builders.structure.createModel(trajectory);
    const structure = await plugin.builders.structure.createStructure(model);
    const { center, radius } = (structure.data as Structure).boundary.sphere;

    let time = now();
    const frame = () => {
      canvas.commit(true);
      canvas.requestDraw();
      canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
    };
    const getVertexCount = (repr: Representation<Structure>) => {
      let count = 0;
      for (const o of repr.renderObjects) if (o.type === 'mesh') count += o.values.uVertexCount.ref.value;
      return count;
    };
    const look = (view: Vec3) =>
      canvas.camera.setState({ target: center, position: Vec3.add(Vec3(), center, view), up: Vec3.create(0, 1, 0) });
    const image = async () => Array.from((await plugin.getImageRaw({ width: Size, height: Size })).data);
    const shot = async (onDemand: boolean) => {
      const cartoon = await plugin.builders.structure.representation.addRepresentation(structure, {
        type: 'cartoon',
        typeParams: { ...Finest, lodTolerance: Tolerance, lodOnDemand: onDemand, gpuCulling },
      } as never);
      const repr = cartoon.cell!.obj!.data.repr as Representation<Structure>;
      look(Vec3.create(0, 0, radius * 40));
      frame();
      const made = getVertexCount(repr);
      // near, and the image at once: its view primed till settled, then rendered once
      look(Vec3.create(0, 0, radius * 0.15));
      const spy = vi.spyOn(ImagePass.prototype as never as { renderOnce(): unknown }, 'renderOnce');
      const first = await image();
      const renders = spy.mock.calls.length;
      spy.mockRestore();
      const count = getVertexCount(repr);
      await plugin.build().delete(cartoon.ref).commit();
      return { first, made, count, renders };
    };

    const whole = await shot(false);
    const wanted = await shot(true);
    expect(wanted.count).toBeGreaterThan(wanted.made * 2);
    expect(wanted.first).toEqual(whole.first);
    expect(wanted.renders).toBe(1);
    // without the wait: the levels made after the image, which shows what was made before it
    ImageWaitTimes.levelsMs = 0;
    const unwaited = await shot(true);
    expect(unwaited.first).not.toEqual(whole.first);
    expect(canvas.graphics.takeErrors?.() ?? []).toEqual([]);
  } finally {
    ImageWaitTimes.levelsMs = levelsMs;
    plugin.dispose();
  }
}

/**
 * The finest levels held (`Canvas3D.holdFinestLevels`, an export's) from a view far off are all of `type`'s, as made at
 * first without levels, kept over the memory while frames are drawn, and let go once released
 */
async function expectFinestHeld(type: 'cartoon' | 'gaussian-surface') {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
  try {
    await plugin.init();
    const canvas = plugin.canvas3d!;
    canvas.setProps({ camera: { ...canvas.props.camera, mode: 'perspective' } });
    const data = await plugin.builders.data.rawData({ data: P53, label: '1tup' });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'mmcif');
    const model = await plugin.builders.structure.createModel(trajectory);
    const structure = await plugin.builders.structure.createStructure(model);
    const { center, radius } = (structure.data as Structure).boundary.sphere;
    let time = now();
    const frames = async (ms: number) => {
      for (const start = now(); now() - start < ms; ) {
        canvas.commit(true);
        canvas.requestDraw();
        canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
        await new Promise((resolve) => setTimeout(resolve, 20));
      }
    };
    /** the triangles of the finest level each unit has: what is exported */
    const add = async (lodTolerance: number) => {
      const added = await plugin.builders.structure.representation.addRepresentation(structure, {
        type,
        typeParams: { ...Finest, resolution: 1, tryUseGpu: false, lodTolerance, lodMemory: 0.01 },
      } as never);
      canvas.commit(true);
      return added;
    };
    const getDrawCount = () => {
      let count = 0;
      for (const o of canvas.getRenderObjects()) count += o.values.drawCount.ref.value as number;
      return count;
    };
    const whole = await add(0);
    const wholeCount = getDrawCount();
    await plugin.build().delete(whole.ref).commit();

    canvas.camera.setState({
      target: center,
      position: Vec3.add(Vec3(), center, Vec3.create(0, 0, radius * 40)),
      up: Vec3.create(0, 1, 0),
    });
    const added = await add(Tolerance);
    await frames(100);
    const coarsest = getDrawCount();
    expect(coarsest).toBeLessThan(wholeCount / 2);
    const release = await canvas.holdFinestLevels();
    const held = getDrawCount();
    expect(held).toBeGreaterThanOrEqual(wholeCount);
    await frames(2500);
    expect(getDrawCount()).toBe(held);
    release();
    release();
    await frames(3000);
    expect(getDrawCount()).toBe(coarsest);

    // given up: nothing held
    const abort = new AbortController();
    const aborted = canvas.holdFinestLevels(abort.signal);
    abort.abort(new Error('no more'));
    await expect(aborted).rejects.toThrow('no more');
    await frames(3000);
    expect(getDrawCount()).toBe(coarsest);

    // updated while held: made again at the finest, not left at the coarsest it starts from
    const { type: old, ...rest } = added.cell!.transform.params as { type: { name: string; params: object } };
    const other = { ...old, params: { ...old.params, resolution: 1.5, linearSegments: 6 } };
    const holding = canvas.holdFinestLevels();
    await plugin
      .build()
      .to(added.ref)
      .update({ ...rest, type: other } as never)
      .commit();
    canvas.commit(true);
    (await holding)();
    const releaseOther = await canvas.holdFinestLevels();
    const otherHeld = getDrawCount();
    releaseOther();
    const releaseBefore = await canvas.holdFinestLevels();
    await plugin
      .build()
      .to(added.ref)
      .update({ ...rest, type: old } as never)
      .commit();
    await canvas.whenLevelsMade();
    expect(getDrawCount()).toBe(held);
    expect(otherHeld).not.toBe(held);
    expect(otherHeld).toBeGreaterThan(coarsest * 2);
    releaseBefore();
  } finally {
    plugin.dispose();
  }
}

/** A cartoon and a surface made without a canvas have their finest level alone, and their levels in one attached after */
async function expectLevelsOnceAttached() {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
  try {
    await plugin.init();
    const data = await plugin.builders.data.rawData({ data: Crambin, label: '1crn' });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'mmcif');
    const model = await plugin.builders.structure.createModel(trajectory);
    const structure = await plugin.builders.structure.createStructure(model);
    const { center, radius } = (structure.data as Structure).boundary.sphere;
    const detached = plugin.detachCanvas3d()!;
    const add = async (type: string, typeParams: object) => {
      const added = await plugin.builders.structure.representation.addRepresentation(structure, {
        type,
        typeParams: { tryUseGpu: false, ...typeParams },
      } as never);
      return added.cell!.obj!.data.repr as Representation<Structure>;
    };
    const count = (repr: Representation<Structure>) =>
      repr.renderObjects.reduce((n, o) => n + (o.values.drawCount.ref.value as number), 0);
    const surface = { quality: 'custom', resolution: 1, tryUseGpu: false };
    const reprs = [await add('cartoon', Finest), await add('gaussian-surface', surface)];
    const counts = reprs.map(count);
    expect(counts).toEqual([
      count(await add('cartoon', { ...Finest, lodTolerance: 0 })),
      count(await add('gaussian-surface', { ...surface, lodTolerance: 0 })),
    ]);

    plugin.attachCanvas3d(detached.canvas3d, detached.canvas3dContext!);
    const canvas = plugin.canvas3d!;
    await canvas.graphics.resources.pending.whenReady();
    canvas.camera.setState({
      target: center,
      position: Vec3.add(Vec3(), center, Vec3.create(0, 0, radius * 40)),
      up: Vec3.create(0, 1, 0),
    });
    expect(await canvas.whenLevelsMade({ anew: true })).toBe(true);
    // the coarsest alone, as far off as this
    for (let i = 0; i < reprs.length; ++i) expect(count(reprs[i])).toBeLessThan(counts[i] / 2);
    expect(canvas.graphics.takeErrors?.() ?? []).toEqual([]);
  } finally {
    plugin.dispose();
  }
}

/**
 * A structure whose size gives a cartoon a low quality (`auto`) has it as fine as a medium one's up close, from far off
 * its coarsest level alone; held for an export at the level about as fine as its size's quality
 */
async function expectAutoRefined() {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
  const thresholds = { ...DefaultQualityThresholds };
  try {
    await plugin.init();
    const canvas = plugin.canvas3d!;
    canvas.setProps({ camera: { ...canvas.props.camera, mode: 'perspective' } });
    const data = await plugin.builders.data.rawData({ data: P53, label: '1tup' });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'mmcif');
    const model = await plugin.builders.structure.createModel(trajectory);
    const structure = await plugin.builders.structure.createStructure(model);
    const { center, radius } = (structure.data as Structure).boundary.sphere;
    const look = (distance: number) =>
      canvas.camera.setState({
        target: center,
        position: Vec3.add(Vec3(), center, Vec3.create(0, 0, distance)),
        up: Vec3.create(0, 1, 0),
      });
    const show = async (typeParams: object) => {
      const added = await plugin.builders.structure.representation.addRepresentation(structure, {
        type: 'cartoon',
        // the trace alone: the nucleotides' quality is the size's
        typeParams: { visuals: ['polymer-trace'], tryUseGpu: false, ...typeParams },
      } as never);
      canvas.commit(true);
      const count = () => canvas.getRenderObjects().reduce((n, o) => n + (o.values.drawCount.ref.value as number), 0);
      return { count, remove: () => plugin.build().delete(added.ref).commit() };
    };
    const image = async () => Array.from((await plugin.getImageRaw({ width: Size, height: Size })).data);

    const run = async (typeParams: object) => {
      look(radius * 40);
      const shown = await show(typeParams);
      const far = shown.count();
      const release = await canvas.holdFinestLevels();
      const held = shown.count();
      release();
      look(radius * 0.15);
      expect(await canvas.whenLevelsMade()).toBe(true);
      const near = { count: shown.count(), image: await image() };
      await shown.remove();
      return { far, held, near };
    };
    const whole = { quality: 'custom', lodTolerance: 0, detail: 0, doubleSided: false };
    const medium = await run({ ...whole, linearSegments: 8, radialSegments: 12 });
    const lower = await run({ ...whole, linearSegments: 2, radialSegments: 4 });
    const lowest = await run({ ...whole, linearSegments: 1, radialSegments: 2 });

    DefaultQualityThresholds.lowestElementCount = 0;
    const autoLowest = await run({});
    expect(autoLowest.far).toBe(lowest.far);
    expect(autoLowest.held).toBe(lowest.far);
    expect(autoLowest.near.count).toBeGreaterThan(lowest.far * 2);
    expect(autoLowest.near.image).toEqual(medium.near.image);

    DefaultQualityThresholds.lowestElementCount = Infinity;
    DefaultQualityThresholds.lowerElementCount = 0;
    const autoLower = await run({});
    expect(autoLower.far).toBe(lowest.far);
    expect(autoLower.held).toBeGreaterThanOrEqual(lower.far);
    expect(autoLower.held).toBeLessThan(medium.far / 2);

    // every level at load: no finer than its size's quality
    const atLoad = await run({ lodOnDemand: false });
    expect(atLoad.far).toBeLessThan(medium.far / 2);
    expect(atLoad.near.count).toBe(atLoad.far);
  } finally {
    Object.assign(DefaultQualityThresholds, thresholds);
    plugin.dispose();
  }
}

/** A small structure's cartoon with the default props has every level at once: no frame of it drawn coarse */
async function expectSmallWhole() {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
  MeshLevelsOnDemand.minResidues = minResidues;
  try {
    await plugin.init();
    const data = await plugin.builders.data.rawData({ data: Crambin, label: '1crn' });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'mmcif');
    const model = await plugin.builders.structure.createModel(trajectory);
    const structure = await plugin.builders.structure.createStructure(model);
    const getLevels = async (typeParams: object) => {
      const added = await plugin.builders.structure.representation.addRepresentation(structure, {
        type: 'cartoon',
        typeParams: { tryUseGpu: false, ...typeParams },
      } as never);
      const repr = added.cell!.obj!.data.repr as Representation<Structure>;
      let count = 0;
      for (const o of repr.renderObjects) count += o.values.drawCount.ref.value as number;
      await plugin.build().delete(added.ref).commit();
      return count;
    };
    const byDefault = await getLevels({});
    expect(byDefault).toBe(await getLevels({ lodOnDemand: false }));
    expect(byDefault).toBeGreaterThan(await getLevels({ lodTolerance: 0 }));
    // as a large one's: the coarsest alone
    MeshLevelsOnDemand.minResidues = 0;
    expect(await getLevels({})).toBeLessThan(byDefault / 4);
  } finally {
    MeshLevelsOnDemand.minResidues = 0;
    plugin.dispose();
  }
}

describe.skipIf(!WebGPU.module)("a cartoon's levels of detail", () => {
  it(
    "of a structure of a low quality by its size are a medium one's up close",
    { tags: ['medium'], timeout: 120_000 },
    () => expectAutoRefined(),
  );

  it('are made once a canvas is attached, the finest alone before', () => expectLevelsOnceAttached(), 60_000);

  it('of a small structure are all made at load', () => expectSmallWhole(), 60_000);

  it.each(['cartoon', 'gaussian-surface'] as const)(
    'held at the finest for an export, from far off and over the memory, till released: %s',
    { tags: ['medium'], timeout: 120_000 },
    (type) => expectFinestHeld(type),
  );

  it(
    'in an image taken at once after the view moved, waits for the levels its view wants',
    { tags: ['medium'], timeout: 120_000 },
    () => expectImageWaits('off'),
  );

  it(
    'in an image taken at once after the view moved, waits for the levels its view wants, culled on the GPU',
    { tags: ['medium'], timeout: 120_000 },
    () => expectImageWaits('on'),
  );

  it('far off is the cartoon built at the coarsest segments', () => expectLevelsAsBuilt([3], false), 60_000);

  it(
    'far off and double sided is the ribbon built single sided: no back face in the interior color',
    { tags: ['medium'], timeout: 60_000 },
    () => expectLevelsAsBuilt([3], false, false, true),
  );

  it(
    'at every level is the cartoon built at its segments: its image, far off its picks and marks',
    { tags: ['medium'], timeout: 120_000 },
    () => expectLevelsAsBuilt([0, 1, 2, 3], true),
  );

  it(
    'made as a view wants them, at every level is the cartoon built at its segments',
    { tags: ['medium'], timeout: 120_000 },
    () => expectLevelsAsBuilt([0, 1, 2, 3], true, true),
  );

  it(
    'made as views want them and over the memory to keep, the levels a view left are let go and made again',
    { tags: ['medium'], timeout: 120_000 },
    () => expectLevelsLetGo(),
  );

  it(
    'of several chains made as views want them draws as with every level made at first',
    { tags: ['medium'], timeout: 120_000 },
    () => expectOnDemandAsMade('off'),
  );

  it(
    'of several chains made as views want them draws as made at first, culled on the GPU',
    { tags: ['medium'], timeout: 120_000 },
    () => expectOnDemandAsMade('on'),
  );

  it(
    'stays drawn in every frame while its finer levels are made and its meshes made again',
    { tags: ['medium'], timeout: 120_000 },
    () => expectDrawnThroughout(),
  );
});
