/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { OrderedSet } from '@molstar/core/data/int';
import { MarkerAction } from '@molstar/core/util/marker-action';
import type { ValueCell } from '@molstar/core/util/value-cell';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { PassTargets } from '@molstar/graphics/canvas3d/passes/pass-targets';
import { SharedLayers } from '@molstar/graphics/gl/renderable/shared-layers';
import type { WebGPUContext } from '@molstar/graphics/gl/webgpu/context';
import { Particle } from '@molstar/model/model/particles/particle-list';
import { drawSettled } from './level-change.js';
import {
  countDiffering,
  createSheet,
  getSheetCenter,
  isOnStore,
  readImage,
  stubImageData,
  withTargetRepr,
} from './target-sheet.js';
import { WebGPU } from './webgpu-module.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';

// The layers by store index of a page store's objects (colors, markers) held once on the GPU for all of them
// (`SharedLayers`): drawn as where each holds its own, marked, and where they moved while an object was hidden.

describe.skipIf(!WebGPU.module)('the layers of the objects of a page store', () => {
  let plugin: Awaited<ReturnType<typeof createWebGPUPlugin>>;
  beforeAll(async () => {
    // the passes' targets not let go by a timer, between two counts of the textures' bytes
    vi.spyOn(PassTargets.prototype, 'scheduleRelease').mockImplementation(() => {});
    stubImageData();
    plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 200, height: 200 });
    await plugin.init();
    const canvas = plugin.canvas3d!;
    canvas.setProps({ camera: { ...canvas.props.camera, manualReset: true } });
  });
  afterAll(() => plugin?.dispose());
  afterEach(() => vi.restoreAllMocks());

  const list = createSheet();

  async function draw() {
    const canvas = plugin.canvas3d!;
    const graphics = canvas.graphics as WebGPUContext;
    const image = async () => {
      await canvas.whenLevelsMade();
      await drawSettled(canvas, 5);
      return readImage(canvas);
    };
    const options = { list, target: getSheetCenter(4), pageStore: 'on' as const, type: 'ball-and-stick' };
    const before = graphics.resources.getByteCounts().texture;
    const drawn = await withTargetRepr(canvas, options, async (repr) => {
      expect(isOnStore(repr)).toBe(true);
      const loci = Particle.Loci(list, OrderedSet.ofBounds(2, 7));
      const mark = (action: MarkerAction) => canvas.mark({ loci, repr }, action);
      const images = [await image()];
      // the balls and, made for the view, the sticks
      const objects = [...repr.renderObjects];
      expect(objects.length).toBeGreaterThan(1);
      // the markers made, so all the layers elsewhere, while an object is not drawn
      objects[1].state.visible = false;
      mark(MarkerAction.Highlight);
      images.push(await image());
      objects[1].state.visible = true;
      images.push(await image());
      const bytes = graphics.resources.getByteCounts().texture - before;
      mark(MarkerAction.RemoveHighlight);
      images.push(await image());
      const { tMarker, tColor } = objects[0].values as { [k: string]: ValueCell<{ count: number }> };
      const slots = tMarker.ref.value.count;
      expect([slots > 1, tColor.ref.value.count]).toEqual([true, slots]);
      return { images, bytes, slots, count: objects.length };
    });
    expect(graphics.takeErrors()).toEqual([]);
    return { ...drawn, left: graphics.resources.getByteCounts().texture - before };
  }

  it('are held once and drawn as those of their own', async () => {
    // the plugin's own textures made
    await draw();
    const shared = await draw();
    vi.spyOn(SharedLayers, 'declare').mockImplementation(() => {});
    const own = await draw();
    expect([shared.left, own.left]).toEqual([0, 0]);
    shared.images.forEach((image, i) => expect(countDiffering(image, own.images[i]), `image ${i}`).toBe(0));
    const [rest, hidden, marked, cleared] = shared.images;
    expect(countDiffering(rest, marked)).toBeGreaterThan(200);
    expect(countDiffering(hidden, marked)).toBeGreaterThan(50);
    expect(countDiffering(rest, cleared)).toBe(0);
    // a byte a slot and four of its color, for each object but one
    const saved = own.bytes - shared.bytes;
    const held = 5 * own.slots * (own.count - 1);
    expect(saved).toBeGreaterThanOrEqual(held);
    // the layers off a texel each
    expect(saved).toBeLessThan(held + 16 * 20 * own.count);
  }, 60_000);
});
