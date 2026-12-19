/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { Vec2, Vec3 } from '@molstar/core/math/linear-algebra';
import { now } from '@molstar/core/util/now';
import { ValueCell } from '@molstar/core/util/value-cell';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { createRenderObject, getNextMaterialId, isMergedRenderObject } from '@molstar/graphics/gl/render-object';
import { SegmentedArray } from '@molstar/graphics/gl/segmented-array';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import type { WebGPUContext } from '@molstar/graphics/gl/contexts/webgpu';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Spheres } from '@molstar/graphics/geo/geometry/spheres/spheres';
import { SpheresBuilder } from '@molstar/graphics/geo/geometry/spheres/spheres-builder';
import { Representation } from '@molstar/graphics/repr/representation';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

/** a compact grid of atoms, filling the view */
const Pdb = `${Array.from({ length: 48 }, (_, i) => {
  const f = (v: number) => v.toFixed(3).padStart(8);
  const serial = String(i + 1).padStart(5);
  const residue = String(i + 1).padStart(4);
  const [x, y, z] = [(i % 4) * 2.5, (Math.floor(i / 4) % 4) * 2.5, Math.floor(i / 16) * 2.5];
  return `ATOM  ${serial}  CA  ALA A${residue}    ${f(x)}${f(y)}${f(z)}  1.00  0.00           C`;
}).join('\n')}\nEND\n`;

/** two chains of the grid's atoms, side by side: an object each */
const TwoChainsPdb = `${Array.from({ length: 48 }, (_, i) => {
  const f = (v: number) => v.toFixed(3).padStart(8);
  const serial = String(i + 1).padStart(5);
  const chain = i < 24 ? 'A' : 'B';
  const residue = String((i % 24) + 1).padStart(4);
  const [x, y, z] = [(i % 4) * 2.5 + (i < 24 ? 0 : 12), (Math.floor(i / 4) % 6) * 2.5, 0];
  return `ATOM  ${serial}  CA  ALA ${chain}${residue}    ${f(x)}${f(y)}${f(z)}  1.00  0.00           C`;
}).join('\n')}\nEND\n`;

const Size = 64;
/** pick positions over the scene and beside it */
const Points = [
  [32, 32],
  [20, 40],
  [44, 24],
  [28, 12],
  [2, 2],
];

// the pick passes replayed from the renderer's draw lists find what they find drawn directly
/**
 * `pdb`'s atoms of each chain as a structure of its own, with a representation each: an object per chain (a
 * representation's units merge into one)
 */
async function addPerChain(
  plugin: HeadlessPluginContext,
  pdb: string,
  representation: { type: string; typeParams?: { [k: string]: unknown } },
) {
  const lines = pdb.split('\n').filter((l) => l.startsWith('ATOM'));
  for (const chain of [...new Set(lines.map((l) => l[21]))]) {
    const text = `${lines.filter((l) => l[21] === chain).join('\n')}\nEND\n`;
    const data = await plugin.builders.data.rawData({ data: text, label: `chain ${chain}` });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
    const model = await plugin.builders.structure.createModel(trajectory);
    const structure = await plugin.builders.structure.createStructure(model);
    await plugin.builders.structure.representation.addRepresentation(structure, representation as never);
  }
}

describe.skipIf(!WebGPU.module)('draw lists on WebGPU', () => {
  it(
    'pick as the direct passes do, replayed',
    { tags: ['medium'] },
    async () => {
      const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
      try {
        await plugin.init();
        const data = await plugin.builders.data.rawData({ data: Pdb, label: 'test' });
        const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
        const model = await plugin.builders.structure.createModel(trajectory);
        const structure = await plugin.builders.structure.createStructure(model);
        await plugin.builders.structure.representation.addRepresentation(structure, { type: 'spacefill' });
        await plugin.builders.structure.representation.addRepresentation(structure, { type: 'cartoon' });
        const canvas = plugin.canvas3d!;
        const { stats } = canvas.graphics;
        const pixelRatio = canvas.graphics.pixelRatio;

        /** the picks at `Points`, each after a drawn frame (the pick passes render again after one) */
        let time = now();
        /** the draw lists replayed by the picks (not by the frames between them) */
        let pickReplays = 0;
        const pickAll = async () => {
          const ids: string[] = [];
          for (const [x, y] of Points) {
            canvas.commit(true);
            canvas.requestDraw();
            canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
            await canvas.graphics.resources.pending.whenReady();
            const replayed = stats.drawLists.replayed;
            const pick = await canvas.asyncIdentify(Vec2.create(x / pixelRatio, y / pixelRatio))?.wait();
            pickReplays += stats.drawLists.replayed - replayed;
            const id = pick?.id;
            ids.push(id ? `${id.objectId}/${id.instanceId}/${id.groupId}` : 'none');
          }
          return ids;
        };

        // compiled, then drawn directly
        await pickAll();
        const direct = await pickAll();
        expect(direct.filter((id) => id !== 'none').length).toBeGreaterThan(1);

        canvas.setProps({ renderer: { ...canvas.props.renderer, drawLists: true } });
        // recorded, then replayed twice
        expect(await pickAll()).toEqual(direct);
        pickReplays = 0;
        expect(await pickAll()).toEqual(direct);
        expect(await pickAll()).toEqual(direct);
        expect(pickReplays).toBeGreaterThan(0);
      } finally {
        plugin.dispose();
      }
    },
    60_000,
  );

  it(
    'record again where the shared quad indices were replaced (grown)',
    { tags: ['medium'] },
    async () => {
      const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
      try {
        await plugin.init();
        const data = await plugin.builders.data.rawData({ data: Pdb, label: 'test' });
        const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
        const model = await plugin.builders.structure.createModel(trajectory);
        const structure = await plugin.builders.structure.createStructure(model);
        await plugin.builders.structure.representation.addRepresentation(structure, { type: 'spacefill' });
        const canvas = plugin.canvas3d!;
        canvas.setProps({
          multiSample: { ...canvas.props.multiSample, mode: 'off' },
          renderer: { ...canvas.props.renderer, drawLists: true },
        });
        const graphics = canvas.graphics as WebGPUContext;
        const { stats } = graphics;
        const passes = plugin.renderer.canvas3dContext!.passes;
        let time = now();
        const frame = async () => {
          canvas.commit(true);
          canvas.requestDraw();
          canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
          await graphics.resources.pending.whenReady();
          return Array.from(await graphics.readRenderTarget(passes.draw.drawTarget, 0, 0, Size, Size));
        };
        // compiled, recorded, then replayed with the first quad indices
        let before = await frame();
        for (let i = 0; i < 8 && stats.drawLists.replayed === 0; ++i) before = await frame();
        expect(stats.drawLists.replayed).toBeGreaterThan(0);

        // replaced (as by more spheres than they hold), the scene unchanged: no recording binds the released buffer
        const { recorded, replayed } = stats.drawLists;
        const id = graphics.quadIndices.id;
        graphics.quadIndices.get(graphics.quadIndices.get(1)!.itemCount + 1);
        expect(graphics.quadIndices.id).not.toBe(id);
        const after = await frame();
        expect(stats.drawLists.replayed).toBe(replayed);
        expect(stats.drawLists.recorded).toBeGreaterThan(recorded);
        expect(after).toEqual(before);
        // replayed again with the new buffer
        expect(await frame()).toEqual(before);
        expect(stats.drawLists.replayed).toBeGreaterThan(replayed);
      } finally {
        plugin.dispose();
      }
    },
    60_000,
  );

  // a later draw of a recording growing the shared indices: the earlier draws bound the released buffer, and the
  // recording, taken as current (its snapshot after the growth), replayed drawing nothing
  it(
    'record again where a draw of the recording grew the shared quad indices',
    { tags: ['medium'] },
    async () => {
      const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
      try {
        await plugin.init();
        const data = await plugin.builders.data.rawData({ data: Pdb, label: 'test' });
        const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
        const model = await plugin.builders.structure.createModel(trajectory);
        const structure = await plugin.builders.structure.createStructure(model);
        await plugin.builders.structure.representation.addRepresentation(structure, { type: 'spacefill' });
        const canvas = plugin.canvas3d!;
        canvas.setProps({
          multiSample: { ...canvas.props.multiSample, mode: 'off' },
          renderer: { ...canvas.props.renderer, drawLists: true },
        });
        const graphics = canvas.graphics as WebGPUContext;
        const { stats, quadIndices } = graphics;
        const passes = plugin.renderer.canvas3dContext!.passes;
        let time = now();
        const frame = async () => {
          canvas.commit(true);
          canvas.requestDraw();
          canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
          await graphics.resources.pending.whenReady();
          return Array.from(await graphics.readRenderTarget(passes.draw.drawTarget, 0, 0, Size, Size));
        };
        let before = await frame();
        for (let i = 0; i < 8 && stats.drawLists.replayed === 0; ++i) before = await frame();
        expect(stats.drawLists.replayed).toBeGreaterThan(0);

        // replaced between frames, so that the next frame records; in it, the first draw binding the indices grows them
        // after (as a later, larger draw would): the recording binds the released buffer
        quadIndices.get(quadIndices.get(1)!.itemCount + 1);
        const get = quadIndices.get.bind(quadIndices);
        let grow = true;
        (quadIndices as { get: typeof quadIndices.get }).get = (itemCount: number) => {
          const current = get(itemCount);
          if (grow && current) {
            grow = false;
            get(current.itemCount + 1);
          }
          return current;
        };
        try {
          // a replay binding the destroyed buffer fails its submit (the frame not drawn; the target keeps the frame before,
          // so its pixels tell nothing): validation errors caught
          const { device } = graphics;
          device.pushErrorScope('validation');
          const recorded = stats.drawLists.recorded;
          expect(await frame()).toEqual(before);
          expect(grow).toBe(false);
          // no recording kept that binds the released buffer: the frames after draw as before, replayed again
          for (let i = 0; i < 3; ++i) expect(await frame()).toEqual(before);
          expect(await device.popErrorScope()).toBeNull();
          expect(stats.drawLists.recorded).toBeGreaterThan(recorded);
        } finally {
          (quadIndices as { get: typeof quadIndices.get }).get = get;
        }
      } finally {
        plugin.dispose();
      }
    },
    60_000,
  );

  // the items of a material share its block: the first drawn after a change writes its slot, the next ones (writing
  // the same) the ring for the rest of the submission; a recording binding the ring, replayed in later submissions,
  // reads what they write there (emissive spheres vanishing or turning transparent). Two objects of one material id
  // made here: a representation's units merge into one object, of a material of its own
  it(
    'replay a shared material changed with the values of its items, not its ring snapshot',
    { tags: ['medium'] },
    async () => {
      const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
      try {
        await plugin.init();
        const canvas = plugin.canvas3d!;
        const materialId = getNextMaterialId();
        const props = { ...PD.getDefaultValues(Spheres.Params), emissive: 0.8 };
        /** a grid of spheres beside the other's: an object of the shared material */
        const createObject = (offset: number) => {
          const builder = SpheresBuilder.create(24, 24);
          for (let i = 0; i < 24; ++i) builder.add((i % 4) * 2.5 + offset, Math.floor(i / 4) * 2.5, 0, i);
          const values = Spheres.Utils.createValuesSimple(builder.getSpheres(), props, Color(0xff8800), 1);
          return createRenderObject('spheres', values, Spheres.Utils.createRenderableState(props), materialId);
        };
        const objects = [createObject(0), createObject(12)];
        for (const [i, object] of objects.entries())
          canvas.add(Representation.fromRenderObject(`spheres ${i}`, object));
        canvas.requestCameraReset({ durationMs: 0 });
        canvas.setProps({
          multiSample: { ...canvas.props.multiSample, mode: 'off' },
          renderer: { ...canvas.props.renderer, drawLists: true },
        });
        const graphics = canvas.graphics as WebGPUContext;
        const { stats } = graphics;
        const passes = plugin.renderer.canvas3dContext!.passes;
        let time = now();
        const frame = async () => {
          canvas.commit(true);
          canvas.requestDraw();
          canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
          await graphics.resources.pending.whenReady();
          return Array.from(await graphics.readRenderTarget(passes.draw.drawTarget, 0, 0, Size, Size));
        };
        const setEmissive = (emissive: number) => {
          for (const object of objects) ValueCell.update(object.values.uEmissive, emissive);
        };
        /** frames until replayed, then the last of them */
        const settle = async () => {
          const replayed = stats.drawLists.replayed;
          let image = await frame();
          for (let i = 0; i < 8 && stats.drawLists.replayed === replayed; ++i) image = await frame();
          expect(stats.drawLists.replayed).toBeGreaterThan(replayed);
          return image;
        };
        const fresh = async () => {
          canvas.setProps({ renderer: { ...canvas.props.renderer, drawLists: false } });
          await frame();
          canvas.setProps({ renderer: { ...canvas.props.renderer, drawLists: true } });
          return settle();
        };

        /**
         * The value changed: the recording binding the ring is not kept, the frame's later submission records the pass
         * again instead of replaying it (with the ring of its own)
         */
        const change = async (emissive: number) => {
          setEmissive(emissive);
          const { replayed } = stats.drawLists;
          const image = await frame();
          expect(stats.drawLists.replayed).toBe(replayed);
          return image;
        };

        await settle();
        const lit = await fresh();
        const dark = await change(0);
        expect(dark).not.toEqual(lit);
        expect(await settle()).toEqual(dark);
        expect(dark).toEqual(await fresh());
        expect(await change(0.8)).toEqual(lit);
        expect(await settle()).toEqual(lit);
      } finally {
        plugin.dispose();
      }
    },
    60_000,
  );

  it(
    'replay with changed markers written, not recorded again (hover)',
    { tags: ['medium'] },
    async () => {
      const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
      try {
        await plugin.init();
        const data = await plugin.builders.data.rawData({ data: Pdb, label: 'test' });
        const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
        const model = await plugin.builders.structure.createModel(trajectory);
        const structure = await plugin.builders.structure.createStructure(model);
        await plugin.builders.structure.representation.addRepresentation(structure, { type: 'spacefill' });
        const canvas = plugin.canvas3d!;
        // one frame per state: no accumulating samples
        canvas.setProps({ multiSample: { ...canvas.props.multiSample, mode: 'off' } });
        const { stats } = canvas.graphics;
        const passes = plugin.renderer.canvas3dContext!.passes;
        let time = now();
        const frame = async () => {
          canvas.commit(true);
          canvas.requestDraw();
          canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
          await canvas.graphics.resources.pending.whenReady();
          return Array.from(await canvas.graphics.readRenderTarget(passes.draw.drawTarget, 0, 0, Size, Size));
        };
        const EveryLoci = { kind: 'every-loci' as const };
        /** the frames of the scene highlighted and not, alternating */
        const toggle = async () => {
          const frames: number[][] = [];
          for (let i = 0; i < 4; ++i) {
            canvas.mark({ loci: EveryLoci }, i % 2 === 0 ? MarkerAction.Highlight : MarkerAction.RemoveHighlight);
            frames.push(await frame());
          }
          return frames;
        };

        // compiled, then drawn directly
        await toggle();
        const direct = await toggle();
        expect(direct[0]).not.toEqual(direct[1]);

        canvas.setProps({ renderer: { ...canvas.props.renderer, drawLists: true } });
        // recorded
        await toggle();
        const { recorded, flushed } = stats.drawLists;
        // the marker changes are data: replayed with it written
        expect(await toggle()).toEqual(direct);
        expect(stats.drawLists.recorded).toBe(recorded);
        expect(stats.drawLists.flushed).toBeGreaterThan(flushed);
      } finally {
        plugin.dispose();
      }
    },
    60_000,
  );

  it('replay the marking passes of marking-only redraws (the camera resting, no new frame)', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
    try {
      await plugin.init();
      const data = await plugin.builders.data.rawData({ data: Pdb, label: 'test' });
      const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
      const model = await plugin.builders.structure.createModel(trajectory);
      const structure = await plugin.builders.structure.createStructure(model);
      await plugin.builders.structure.representation.addRepresentation(structure, { type: 'spacefill' });
      const canvas = plugin.canvas3d!;
      canvas.setProps({
        multiSample: { ...canvas.props.multiSample, mode: 'off' },
        renderer: { ...canvas.props.renderer, drawLists: true },
      });
      const { stats } = canvas.graphics;
      let time = now();
      canvas.commit(true);
      canvas.requestDraw();
      canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
      await canvas.graphics.resources.pending.whenReady();
      const EveryLoci = { kind: 'every-loci' as const };
      /** highlighted and not, alternating, each redrawn as marking only (no draw requested) */
      const toggle = async () => {
        for (let i = 0; i < 4; ++i) {
          canvas.mark({ loci: EveryLoci }, i % 2 === 0 ? MarkerAction.Highlight : MarkerAction.RemoveHighlight);
          canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
          await canvas.graphics.resources.pending.whenReady();
        }
      };

      // compiled, then recorded
      await toggle();
      await toggle();
      const { recorded, replayed } = stats.drawLists;
      await toggle();
      await toggle();
      expect(stats.drawLists.replayed).toBeGreaterThan(replayed);
      expect(stats.drawLists.recorded).toBe(recorded);
    } finally {
      plugin.dispose();
    }
  }, 60_000);

  it(
    'hover single groups and whole objects: changing chunks of few objects drawn directly, nothing recorded again',
    { tags: ['medium'] },
    async () => {
      const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
      try {
        await plugin.init();
        await addPerChain(plugin, TwoChainsPdb, { type: 'spacefill' });
        const canvas = plugin.canvas3d!;
        canvas.setProps({
          multiSample: { ...canvas.props.multiSample, mode: 'off' },
          renderer: { ...canvas.props.renderer, drawLists: true },
        });
        const { stats } = canvas.graphics;
        let time = now();
        canvas.commit(true);
        canvas.requestDraw();
        canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
        await canvas.graphics.resources.pending.whenReady();
        const objects = canvas.getRenderObjects().filter((o) => o.state.visible);
        expect(objects.length).toBe(2);
        /** a hover moving over the groups (atoms): the previous highlight removed, the next one added, marking only */
        let previous: ReturnType<typeof canvas.getLoci> | undefined;
        const hover = async (objectIndex: number, group: number) => {
          const loci = canvas.getLoci({ objectId: objects[objectIndex].id, instanceId: 0, groupId: group });
          if (previous) canvas.mark(previous, MarkerAction.RemoveHighlight);
          canvas.mark(loci, MarkerAction.Highlight);
          previous = loci;
          canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
          await canvas.graphics.resources.pending.whenReady();
        };
        const counts = () => ({ ...stats.drawLists });
        const delta = (a: ReturnType<typeof counts>, b: ReturnType<typeof counts>) => ({
          replayed: b.replayed - a.replayed,
          flushed: b.flushed - a.flushed,
          recorded: b.recorded - a.recorded,
          direct: b.chunksDirect - a.chunksDirect,
        });

        // compiled, then recorded
        for (let g = 0; g < 4; ++g) await hover(0, g);
        for (let g = 0; g < 4; ++g) await hover(0, g);
        const within0 = counts();
        for (let g = 4; g < 12; ++g) await hover(0, g);
        const within = delta(within0, counts());
        const across0 = counts();
        for (let g = 0; g < 8; ++g) await hover(g % 2, g);
        const across = delta(across0, counts());

        /** a hover marking a whole object (every group of it), marking only */
        let previousObject: ReturnType<typeof canvas.getLoci>[] = [];
        const hoverObject = async (objectIndex: number) => {
          for (const loci of previousObject) canvas.mark(loci, MarkerAction.RemoveHighlight);
          previousObject = Array.from({ length: 24 }, (_, g) =>
            canvas.getLoci({ objectId: objects[objectIndex].id, instanceId: 0, groupId: g }),
          );
          for (const loci of previousObject) canvas.mark(loci, MarkerAction.Highlight);
          canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
          await canvas.graphics.resources.pending.whenReady();
        };
        if (previous) canvas.mark(previous, MarkerAction.RemoveHighlight);
        for (let i = 0; i < 4; ++i) await hoverObject(i % 2);
        const whole0 = counts();
        for (let i = 0; i < 8; ++i) await hoverObject(i % 2);
        const whole = delta(whole0, counts());

        // marking's depth is read from the scene's (a quad): the mask pass alone draws objects. The hovered object's chunk
        // changes every frame and holds few objects: drawn directly (a flush and a replay cost more there), the other
        // chunk replayed, nothing recorded again
        expect(within.recorded).toBe(0);
        expect(within.replayed).toBe(8);
        expect(within.direct).toBe(8);
        // across objects and whole objects: the mask pass draws the marked objects only, recorded again at most when
        // they change
        expect(across.replayed).toBeGreaterThanOrEqual(8);
        expect(across.recorded).toBeLessThanOrEqual(8);
        expect(whole.replayed).toBeGreaterThanOrEqual(8);
        expect(whole.recorded).toBeLessThanOrEqual(8);
      } finally {
        plugin.dispose();
      }
    },
    60_000,
  );

  it(
    'draw the marker ranges uploaded as a whole upload of the layer draws them',
    { tags: ['medium'] },
    async () => {
      const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
      try {
        await plugin.init();
        const data = await plugin.builders.data.rawData({ data: TwoChainsPdb, label: 'test' });
        const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
        const model = await plugin.builders.structure.createModel(trajectory);
        const structure = await plugin.builders.structure.createStructure(model);
        await plugin.builders.structure.representation.addRepresentation(structure, { type: 'spacefill' });
        const canvas = plugin.canvas3d!;
        // highlights tint the color of the draw pass (not drawn by the marking pass)
        canvas.setProps({
          multiSample: { ...canvas.props.multiSample, mode: 'off' },
          marking: { ...canvas.props.marking, enabled: false },
        });
        const passes = plugin.renderer.canvas3dContext!.passes;
        let time = now();
        const frame = async () => {
          canvas.commit(true);
          canvas.requestDraw();
          canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
          await canvas.graphics.resources.pending.whenReady();
          return Array.from(await canvas.graphics.readRenderTarget(passes.draw.drawTarget, 0, 0, Size, Size));
        };
        await frame();
        const plain = await frame();
        const objects = canvas.getRenderObjects().filter((o) => o.state.visible);
        // single atoms highlighted and unhighlighted: the marker layer uploaded by its changed ranges
        let previous: ReturnType<typeof canvas.getLoci> | undefined;
        for (const group of [3, 17, 8, 20, 11]) {
          const loci = canvas.getLoci({ objectId: objects[0].id, instanceId: 0, groupId: group });
          if (previous) canvas.mark(previous, MarkerAction.RemoveHighlight);
          canvas.mark(loci, MarkerAction.Highlight);
          previous = loci;
          await frame();
        }
        const ranged = await frame();
        // the same markers uploaded whole (an update without logged ranges)
        for (const o of objects) ValueCell.update(o.values.tMarker, o.values.tMarker.ref.value);
        const whole = await frame();
        expect(ranged).not.toEqual(plain);
        expect(ranged).toEqual(whole);
      } finally {
        plugin.dispose();
      }
    },
    60_000,
  );

  it.each([
    ['cartoon', true],
    ['cartoon', false],
    ['spacefill', true],
  ] as const)(
    'hover residue after residue (%s, marking pass %s): no earlier highlight stays',
    { tags: ['medium'] },
    async (type, marking) => {
      const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
      try {
        await plugin.init();
        const data = await plugin.builders.data.rawData({ data: TwoChainsPdb, label: 'test' });
        const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
        const model = await plugin.builders.structure.createModel(trajectory);
        const structure = await plugin.builders.structure.createStructure(model);
        await plugin.builders.structure.representation.addRepresentation(structure, { type });
        const canvas = plugin.canvas3d!;
        canvas.setProps({
          multiSample: { ...canvas.props.multiSample, mode: 'off' },
          marking: { ...canvas.props.marking, enabled: marking },
        });
        const passes = plugin.renderer.canvas3dContext!.passes;
        let time = now();
        const frame = async () => {
          canvas.commit(true);
          canvas.requestDraw();
          canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
          await canvas.graphics.resources.pending.whenReady();
          return Array.from(await canvas.graphics.readRenderTarget(passes.draw.drawTarget, 0, 0, Size, Size));
        };
        await frame();
        const objects = canvas.getRenderObjects().filter((o) => o.state.visible);
        const loci = (group: number) => canvas.getLoci({ objectId: objects[0].id, instanceId: 0, groupId: group });
        // hovers as the viewer issues them: the previous one cleared (all clear for a moment), the next one marked
        let previous: ReturnType<typeof canvas.getLoci> | undefined;
        for (const group of [3, 17, 8, 20]) {
          if (previous) canvas.mark(previous, MarkerAction.RemoveHighlight);
          canvas.mark(loci(group), MarkerAction.Highlight);
          previous = loci(group);
          await frame();
        }
        const hovered = await frame();
        // the last residue alone, its markers uploaded whole
        canvas.mark(previous!, MarkerAction.RemoveHighlight);
        await frame();
        canvas.mark(previous!, MarkerAction.Highlight);
        for (const o of objects) ValueCell.update(o.values.tMarker, o.values.tMarker.ref.value);
        const alone = await frame();
        expect(hovered).toEqual(alone);
      } finally {
        plugin.dispose();
      }
    },
    60_000,
  );

  it(
    'draw the marker parts of a merged object uploaded as a whole upload of its layer draws them',
    { tags: ['medium'] },
    async () => {
      const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
      try {
        await plugin.init();
        const data = await plugin.builders.data.rawData({ data: TwoChainsPdb, label: 'test' });
        const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
        const model = await plugin.builders.structure.createModel(trajectory);
        const structure = await plugin.builders.structure.createStructure(model);
        await plugin.builders.structure.representation.addRepresentation(structure, {
          type: 'spacefill',
          typeParams: {},
        });
        const canvas = plugin.canvas3d!;
        canvas.setProps({
          multiSample: { ...canvas.props.multiSample, mode: 'off' },
          marking: { ...canvas.props.marking, enabled: false },
        });
        const passes = plugin.renderer.canvas3dContext!.passes;
        let time = now();
        const frame = async () => {
          canvas.commit(true);
          canvas.requestDraw();
          canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
          await canvas.graphics.resources.pending.whenReady();
          return Array.from(await canvas.graphics.readRenderTarget(passes.draw.drawTarget, 0, 0, Size, Size));
        };
        await frame();
        const plain = await frame();
        const merged = canvas.getRenderObjects().find((o) => o.state.visible && isMergedRenderObject(o));
        if (!merged) throw new Error('expected a merged render object');
        // single atoms of both members (an instance each) highlighted and unhighlighted: the changed members' parts written
        let previous: ReturnType<typeof canvas.getLoci> | undefined;
        for (const [instanceId, groupId] of [
          [0, 3],
          [1, 5],
          [0, 8],
          [1, 2],
        ]) {
          const loci = canvas.getLoci({ objectId: merged.id, instanceId, groupId });
          if (previous) canvas.mark(previous, MarkerAction.RemoveHighlight);
          canvas.mark(loci, MarkerAction.Highlight);
          previous = loci;
          await frame();
        }
        const parts = await frame();
        // the same markers uploaded whole: a new segmented array of the same parts
        const image = merged.values.tMarker.ref.value;
        const array = image.array as unknown as SegmentedArray;
        const copy = SegmentedArray.create(
          array.ctor,
          array.parts.map((p) => ({ ...p })),
          array.length,
        );
        ValueCell.update(merged.values.tMarker, { ...image, array: copy as unknown as Uint8Array });
        const whole = await frame();
        expect(parts).not.toEqual(plain);
        expect(parts).toEqual(whole);
      } finally {
        plugin.dispose();
      }
    },
    60_000,
  );

  it(
    'replay without planning only while nothing the plan read changed (state, camera)',
    { tags: ['medium'] },
    async () => {
      const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
      try {
        await plugin.init();
        const data = await plugin.builders.data.rawData({ data: Pdb, label: 'test' });
        const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
        const model = await plugin.builders.structure.createModel(trajectory);
        const structure = await plugin.builders.structure.createStructure(model);
        const repr = await plugin.builders.structure.representation.addRepresentation(structure, { type: 'spacefill' });
        await plugin.builders.structure.representation.addRepresentation(structure, { type: 'cartoon' });
        const canvas = plugin.canvas3d!;
        canvas.setProps({ multiSample: { ...canvas.props.multiSample, mode: 'off' } });
        const { stats } = canvas.graphics;
        const passes = plugin.renderer.canvas3dContext!.passes;
        let time = now();
        const frame = async () => {
          canvas.commit(true);
          canvas.requestDraw();
          canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
          await canvas.graphics.resources.pending.whenReady();
          return Array.from(await canvas.graphics.readRenderTarget(passes.draw.drawTarget, 0, 0, Size, Size));
        };
        const reprObject = plugin.state.data.select(repr!.ref)[0].obj!.data.repr;
        const snapshot = canvas.camera.getSnapshot();
        /** still, the spacefill hidden, the camera moved, the spacefill shown again: each frame twice */
        const sequence = async () => {
          const frames: number[][] = [];
          frames.push(await frame(), await frame());
          reprObject.setState({ visible: false });
          frames.push(await frame(), await frame());
          canvas.camera.setState({ position: Vec3.add(Vec3(), snapshot.position, Vec3.create(4, 0, 0)) }, 0);
          frames.push(await frame(), await frame());
          reprObject.setState({ visible: true });
          frames.push(await frame(), await frame());
          canvas.camera.setState(snapshot, 0);
          return frames;
        };

        // compiled, then drawn directly
        await sequence();
        const direct = await sequence();
        // hidden, and shown with the camera moved
        expect(direct[0]).not.toEqual(direct[2]);
        expect(direct[0]).not.toEqual(direct[6]);

        canvas.setProps({ renderer: { ...canvas.props.renderer, drawLists: true } });
        await sequence();
        const unplanned = stats.drawLists.unplanned;
        expect(await sequence()).toEqual(direct);
        // the second frame of each state replays without planning
        expect(stats.drawLists.unplanned).toBeGreaterThan(unplanned);
      } finally {
        plugin.dispose();
      }
    },
    60_000,
  );

  it(
    'replay unculled while objects enter and leave the view, culled again at rest',
    { tags: ['medium'] },
    async () => {
      const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
      try {
        await plugin.init();
        // an object per chain, side by side (12 Å apart); drawn alike at every distance (no levels)
        await addPerChain(plugin, TwoChainsPdb, {
          type: 'gaussian-surface',
          typeParams: { tryUseGpu: false },
        });
        const canvas = plugin.canvas3d!;
        canvas.setProps({ multiSample: { ...canvas.props.multiSample, mode: 'off' } });
        const { stats } = canvas.graphics;
        const passes = plugin.renderer.canvas3dContext!.passes;
        let time = now();
        canvas.commit(true);
        canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
        expect(canvas.getRenderObjects().filter((o) => o.state.visible).length).toBe(2);
        const frame = async () => {
          canvas.requestDraw();
          canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
          await canvas.graphics.resources.pending.whenReady();
          return Array.from(await canvas.graphics.readRenderTarget(passes.draw.drawTarget, 0, 0, Size, Size));
        };
        const snapshot = canvas.camera.getSnapshot();
        /** close in on the first chain, then sideways and back: the first leaves the view and enters again */
        const view = (dx: number) => {
          const target = Vec3.create(3.75 + dx, snapshot.target[1], snapshot.target[2]);
          const offset = Vec3.scale(Vec3(), Vec3.sub(Vec3(), snapshot.position, snapshot.target), 0.1);
          canvas.camera.setState({ ...snapshot, target, position: Vec3.add(Vec3(), target, offset) }, 0);
        };
        /** chunks recorded or drawn directly while moving (few objects: drawn directly while they change) */
        let notReplayed = 0;
        const sequence = async () => {
          const frames: number[][] = [];
          view(0);
          frames.push(await frame(), await frame(), await frame());
          const before = stats.drawLists.chunksRecorded + stats.drawLists.chunksDirect;
          for (let i = 1; i <= 6; ++i) {
            view(i % 2 === 1 ? 18 : 0);
            frames.push(await frame());
          }
          notReplayed = stats.drawLists.chunksRecorded + stats.drawLists.chunksDirect - before;
          // at rest
          for (let i = 0; i < 12; ++i) frames.push(await frame());
          canvas.camera.setState(snapshot, 0);
          return frames;
        };

        await sequence();
        const direct = await sequence();
        // the view moved: the first chain in view and out of it
        expect(direct[0]).not.toEqual(direct[3]);

        canvas.setProps({ renderer: { ...canvas.props.renderer, drawLists: true } });
        await sequence();
        expect(await sequence()).toEqual(direct);
        // the moves record once, as they start (culled at rest before), not per frame
        expect(notReplayed).toBeLessThanOrEqual(2);
      } finally {
        plugin.dispose();
      }
    },
    60_000,
  );

  it(
    'replay solid interiors while the camera moves, their caps of the near cut as drawn directly',
    { tags: ['medium'] },
    async () => {
      const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
      try {
        await plugin.init();
        // solid interiors on by default for Gaussian surfaces; an object per chain
        await addPerChain(plugin, TwoChainsPdb, {
          type: 'gaussian-surface',
          typeParams: { tryUseGpu: false },
        });
        const canvas = plugin.canvas3d!;
        canvas.setProps({ multiSample: { ...canvas.props.multiSample, mode: 'off' } });
        const { stats } = canvas.graphics;
        const passes = plugin.renderer.canvas3dContext!.passes;
        let time = now();
        canvas.commit(true);
        canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
        const objects = canvas.getRenderObjects().filter((o) => o.state.visible);
        expect(objects.length).toBe(2);
        expect(
          objects.every((o) => (o.values as { dSolidInterior?: ValueCell<boolean> }).dSolidInterior?.ref.value),
        ).toBe(true);
        // nothing to commit: the camera alone changes
        const frame = async () => {
          canvas.requestDraw();
          canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
          await canvas.graphics.resources.pending.whenReady();
          return Array.from(await canvas.graphics.readRenderTarget(passes.draw.drawTarget, 0, 0, Size, Size));
        };
        const snapshot = canvas.camera.getSnapshot();
        /** still, the camera moved sideways step by step, then close enough for the near plane to cut both surfaces */
        const sequence = async () => {
          const frames: number[][] = [];
          frames.push(await frame(), await frame());
          for (let i = 1; i <= 3; ++i) {
            canvas.camera.setState({ position: Vec3.add(Vec3(), snapshot.position, Vec3.create(i, 0, 0)) }, 0);
            frames.push(await frame());
          }
          // the near plane within an ångström of the surfaces' middle (`radius`: the near plane at the distance less it)
          canvas.camera.setState({ ...snapshot, radius: snapshot.radius * 0.05 }, 0);
          frames.push(await frame(), await frame());
          canvas.camera.setState(snapshot, 0);
          return frames;
        };

        // compiled, then drawn directly
        await sequence();
        const direct = await sequence();
        // moved, and cut by the near plane
        expect(direct[0]).not.toEqual(direct[4]);
        expect(direct[0]).not.toEqual(direct[5]);

        canvas.setProps({ renderer: { ...canvas.props.renderer, drawLists: true } });
        await sequence();
        const { chunksDirect } = stats.drawLists;
        expect(await sequence()).toEqual(direct);
        // the objects' chunk replays while the view changes: their draws do not depend on it, their caps are drawn after
        expect(stats.drawLists.chunksDirect).toBe(chunksDirect);
      } finally {
        plugin.dispose();
      }
    },
    60_000,
  );
});
