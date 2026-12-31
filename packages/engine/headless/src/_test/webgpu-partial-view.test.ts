/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterAll, beforeAll, describe, it } from 'vitest';
import type { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { CanvasSize, expectAsAlone, showPartialView } from './partial-view.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

describe.skipIf(!WebGPU.module)('a view of part of a canvas on WebGPU', () => {
  let plugin: HeadlessPluginContext;

  beforeAll(async () => {
    if (!WebGPU.module) return;
    plugin = await createWebGPUPlugin(DefaultPluginSpec(), CanvasSize);
    await showPartialView(plugin, 'even');
  });
  afterAll(() => plugin?.dispose());

  for (const effect of ['occlusion', 'outlines'] as const) {
    it(`has the ${effect} of an image of its own`, () => expectAsAlone(plugin, 'even', effect));
  }

  for (const effect of ['multi-scale occlusion', 'shadows', 'depth of field', 'marking'] as const) {
    it(`has the ${effect} of an image of its own`, { tags: ['medium'] }, () => expectAsAlone(plugin, 'even', effect));
  }
});

describe.skipIf(!WebGPU.module)('a view at an odd offset on WebGPU', { tags: ['medium'] }, () => {
  let plugin: HeadlessPluginContext;

  beforeAll(async () => {
    if (!WebGPU.module) return;
    plugin = await createWebGPUPlugin(DefaultPluginSpec(), CanvasSize);
    await showPartialView(plugin, 'odd');
  });
  afterAll(() => plugin?.dispose());

  for (const effect of ['bloom', 'glow light'] as const) {
    it(`has the ${effect} of an image of its own`, () => expectAsAlone(plugin, 'odd', effect));
  }
});
