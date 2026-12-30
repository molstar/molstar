/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import type { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import {
  CanvasSize,
  expectCapsFlat,
  expectLitByRoom,
  expectPanoramaShown,
  expectReflectedOutdoors,
  expectUnlitDrawn,
  RoomViews,
} from './room-light.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

// what `webgl-room-light` tests of the GLSL shaders, of the WGSL ones
describe.skipIf(!WebGPU.module)('the light of a room on WebGPU', () => {
  let plugin: HeadlessPluginContext;

  beforeAll(async () => {
    plugin = await createWebGPUPlugin(DefaultPluginSpec(), CanvasSize);
  });
  afterAll(() => plugin?.dispose());

  for (const [i, [name, view]] of Object.entries(RoomViews).entries()) {
    it(`lights ${name}`, i ? { tags: ['medium'] } : {}, () => expectLitByRoom(plugin, view));
  }

  it('leaves what is not lit in its colors', () => expectUnlitDrawn(plugin));

  it('comes from where a panorama is shown', { tags: ['medium'] }, () => expectPanoramaShown(plugin));

  it('mirrors in a cap as something flat', { tags: ['medium'] }, () => expectCapsFlat(plugin));

  it('colors what surfaces reflect onto each other, by illumination', { tags: ['medium'] }, async () => {
    expect(await expectReflectedOutdoors(plugin)).toBe(true);
  });
});
