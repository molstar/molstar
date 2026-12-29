/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util/value-cell';
import { Camera } from '../../canvas3d/camera.js';
import { createFrame } from '../renderable.js';
import { SharedLayers } from '../renderable/shared-layers.js';
import { createDataArray, type DataArray } from '../renderable/util.js';
import { Renderer } from '../renderer.js';
import { Scene } from '../scene.js';
import { createBufferPages } from '../webgpu/buffer-pages.js';
import { createWebGPUContext, type WebGPUDrawContext } from '../webgpu/context.js';
import { type DataLayer, getDataLayerPage } from '../webgpu/data-layers.js';
import { acquireSharedLayerPages, createLayerPages, getItemLayerPages, getSharedPage } from '../webgpu/layer-pages.js';
import { createSpheresObject } from './frame-cases.js';
import { createGeometryDevice } from './stub-geometry.js';

// The theme layers of render items in the data pages: an item's own, and those several items read by the same cells,
// held once for all of them (a page store's objects).

const PageSize = 1024;

/** what layer pages use of a context, its buffers' writes and copies recorded */
function createContext(dataBindingSize = PageSize) {
  const writes: { offset: number; size: number }[] = [];
  const copies = vi.fn();
  let buffers = 0;
  const device = {
    createBuffer: (d: { size: number }) => {
      buffers += 1;
      return { size: d.size, destroy: () => void (buffers -= 1) };
    },
    queue: {
      writeBuffer: (_: unknown, offset: number, _data: unknown, _from: number, size: number) =>
        void writes.push({ offset, size }),
      submit: () => {},
    },
    createCommandEncoder: () => ({ copyBufferToBuffer: copies, finish: () => ({}) }),
  } as unknown as GPUDevice;
  const dataPages = createBufferPages(device, { usage: 0, pageSize: PageSize, label: 'test', getSubmitCount: () => 0 });
  const warnUnsupported = vi.fn();
  const ctx = {
    dataBindingSize,
    dataPages,
    byteCounts: { texture: 0 },
    warnUnsupported,
    inCallerFrame: () => false,
    flush: () => {},
  } as unknown as WebGPUDrawContext;
  return { ctx, writes, copies, warnUnsupported };
}

const createLayer = (count: number, itemSize = 1) =>
  ValueCell.create<DataArray<Uint8Array>>({ ...createDataArray(count, itemSize, Uint8Array), hasRoom: true });

describe('layers several items read', () => {
  it('are held once, until the last item lets go', () => {
    const { ctx, writes } = createContext();
    const layers: SharedLayers = new Map([
      ['tColor', createLayer(16, 4)],
      ['tMarker', createLayer(16)],
    ]);
    SharedLayers.declare(layers);
    expect(SharedLayers.of(layers.get('tMarker')!)).toBe(layers);
    expect(SharedLayers.of(createLayer(1))).toBeUndefined();

    const first = acquireSharedLayerPages(ctx, layers);
    const second = acquireSharedLayerPages(ctx, layers);
    expect(second.pages).toBe(first.pages);
    expect([first.holders, second.holders]).toEqual([2, 2]);
    expect(first.pages.update(3)).toBe(true);
    const { byteCount } = first.pages;
    expect(byteCount).toBe(64 + 16);
    expect(ctx.byteCounts.texture).toBe(byteCount);
    const written = writes.length;
    // the first brought them up to date
    expect(second.pages.update(3)).toBe(true);
    expect(writes.length).toBe(written);

    first.release();
    first.release();
    expect(second.holders).toBe(1);
    expect(ctx.byteCounts.texture).toBe(byteCount);
    second.release();
    expect(ctx.byteCounts.texture).toBe(0);

    const again = acquireSharedLayerPages(ctx, layers);
    expect(again.pages).not.toBe(first.pages);
    again.release();
  });

  it('move where one before them is made, copied and not written again', () => {
    const { ctx, copies, writes } = createContext();
    const markers = createLayer(1);
    const opacities = createLayer(16);
    const layers: SharedLayers = new Map([
      ['tMarker', markers],
      ['tTransparency', opacities],
    ]);
    const { pages, release } = acquireSharedLayerPages(ctx, layers);
    pages.update(3);
    const offsets = pages.offsets.map((o) => o.ref.value);

    ValueCell.update(opacities, opacities.ref.value);
    pages.update(3);
    expect(pages.offsets.map((o) => o.ref.value)).toEqual(offsets);

    writes.length = 0;
    // the markers made (a texel until then): the layer after them moves, by a copy
    ValueCell.update(markers, { ...createDataArray(64, 1, Uint8Array), hasRoom: true });
    pages.update(3);
    expect(copies).toHaveBeenCalled();
    expect(writes.map((w) => w.size)).toEqual([64]);
    expect(pages.offsets.map((o) => o.ref.value)).not.toEqual(offsets);
    expect(pages.find('tTransparency')!.offset).toBe(64);
    release();
  });

  it.each([
    ['read by both items', true],
    ["an item's own", false],
  ])('are bound anew by the recordings of every item where they moved: %s', async (_, isShared) => {
    const ctx = createWebGPUContext(createGeometryDevice().device, {
      width: 64,
      height: 64,
      drawsInBundles: true,
      fragDepthInBundles: true,
    });
    const camera = new Camera({ position: Vec3.create(0, 0, 50) });
    camera.viewport = { x: 0, y: 0, width: 64, height: 64 };
    camera.update();
    const renderer = Renderer.create(ctx, { drawLists: true });
    renderer.setViewport(0, 0, 64, 64);
    const objects = [createSpheresObject(4, 0), createSpheresObject(4, 1)];
    const [first, second] = objects.map((o) => o.values as unknown as { [k: string]: ValueCell<any> });
    if (isShared) {
      second.tPositionGroup = first.tPositionGroup;
      SharedLayers.declare(new Map([['tPositionGroup', first.tPositionGroup]]));
    }
    // a scene an object: a recording each
    const scenes = objects.map((object) => {
      const scene = Scene.create(ctx);
      scene.add(object);
      scene.commit();
      return scene;
    });
    /** the draws of each scene that were replayed */
    const frame = () => {
      const replayed = scenes.map((scene) => {
        const before = ctx.stats.calls.replayed;
        renderer.update(camera, scene, createFrame());
        ctx.beginRenderPass('drawing-buffer');
        renderer.renderOpaque(scene.primitives, camera);
        ctx.endRenderPass();
        return ctx.stats.calls.replayed - before;
      });
      ctx.flush();
      return replayed;
    };
    for (let i = 0; i < 6; ++i) {
      frame();
      await ctx.resources.pending.whenReady();
    }
    expect(frame()).toEqual([1, 1]);

    for (const cell of new Set([first.tPositionGroup, second.tPositionGroup])) {
      ValueCell.update(cell, createDataArray(4000, cell.ref.value.itemSize, Float32Array));
    }
    // drawn before their updates: recorded with the layer's new version, where it was
    for (let i = 0; i < 3; ++i) frame();
    expect(frame()).toEqual([1, 1]);
    for (let i = 0; i < 2; ++i) scenes[i].update([objects[i]], true);
    expect(frame()).toEqual([0, 0]);
    ctx.destroy();
  });

  it("are in pages of their own, an item's own layers in the first", () => {
    const { ctx } = createContext(256);
    const layers: SharedLayers = new Map([
      ['tColor', createLayer(64, 4)],
      ['tMarker', createLayer(64)],
    ]);
    const shared = acquireSharedLayerPages(ctx, layers);
    expect(shared.pages.update(3)).toBe(true);
    expect(shared.pages.pageCount).toBe(2);
    const own = createLayerPages(ctx, 'an item', ['tSize'], { tSize: createLayer(8, 4) });
    expect(own.update(2)).toBe(true);

    const schemaLayers: DataLayer[] = ['tSize', 'tColor', 'tMarker'];
    const pages = getItemLayerPages(schemaLayers, own, shared.pages, ['tColor', 'tMarker']);
    const pageOf = schemaLayers.map((_, i) => getDataLayerPage(pages, i));
    expect(pageOf[0]).toBe(0);
    expect(new Set(pageOf).size).toBe(3);
    for (const [k, l] of (['tColor', 'tMarker'] as const).entries()) {
      const page = shared.pages.pageOf[shared.pages.layers.indexOf(l)];
      expect(pageOf[1 + k]).toBe(getSharedPage(page));
    }
    own.destroy();
    shared.release();
    expect(ctx.byteCounts.texture).toBe(0);
  });

  it('are in the pages they have once a layer expected is made: no other layout then, nor too many', () => {
    const { ctx, warnUnsupported } = createContext(256);
    const colors = createLayer(48, 4);
    const markers = ValueCell.create<DataArray<Uint8Array>>({ ...createDataArray(1, 1, Uint8Array), expected: 128 });
    const own = createLayerPages(ctx, 'an item', ['tColor', 'tMarker'], { tColor: colors, tMarker: markers });
    // refused before it is made, not as it is
    expect(own.update(1)).toBe(false);
    expect(warnUnsupported).toHaveBeenCalledTimes(1);
    expect(own.update(2)).toBe(true);
    expect(own.pageCount).toBe(2);
    expect(own.byteCount).toBe(192 + 16);
    const { layout } = own;
    const pageOf = [...own.pageOf];
    ValueCell.update(markers, { ...createDataArray(128, 1, Uint8Array), hasRoom: true });
    expect(own.update(2)).toBe(true);
    expect(own.layout).toBe(layout);
    expect(own.pageOf).toEqual(pageOf);
    expect(own.byteCount).toBe(192 + 128);
    own.destroy();
    expect(ctx.byteCounts.texture).toBe(0);
  });

  it('are not drawn where they are more than the bindings left, until they fit', () => {
    const { ctx, warnUnsupported } = createContext(256);
    const colors = createLayer(64, 4);
    const markers = createLayer(64);
    const own = createLayerPages(ctx, 'an item', ['tColor', 'tMarker'], { tColor: colors, tMarker: markers });
    expect(own.update(1)).toBe(false);
    expect(own.update(1)).toBe(false);
    expect(warnUnsupported).toHaveBeenCalledTimes(1);
    expect(own.update(2)).toBe(true);
    expect(own.pageCount).toBe(2);
    // fewer pages than it is in: laid out again, not taken as they are
    expect(own.update(1)).toBe(false);
    ValueCell.update(colors, createDataArray(16, 4, Uint8Array));
    expect(own.update(1)).toBe(true);
    expect(own.pageCount).toBe(1);
    own.destroy();
    expect(ctx.byteCounts.texture).toBe(0);
  });
});
