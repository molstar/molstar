/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { createRequire } from 'node:module';
import { afterAll, beforeAll, describe, it } from 'vitest';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { CanvasSize, expectAsAlone, showPartialView } from './partial-view.js';

const require = createRequire(import.meta.url);
let glModule: typeof import('gl') | undefined;
try {
  glModule = require('gl') as typeof import('gl');
  if (!glModule(1, 1)) glModule = undefined;
} catch {
  glModule = undefined;
}

// what `webgpu-partial-view` tests of the WGSL shaders, of the GLSL ones
describe.skipIf(!glModule)('a view of part of a canvas on WebGL', { tags: ['medium'] }, () => {
  let plugin: HeadlessPluginContext;

  beforeAll(async () => {
    plugin = await HeadlessPluginContext.create({ gl: glModule! }, DefaultPluginSpec(), CanvasSize);
    await showPartialView(plugin, 'even');
  });
  afterAll(() => plugin?.dispose());

  for (const effect of [
    'occlusion',
    'multi-scale occlusion',
    'outlines',
    'shadows',
    'depth of field',
    'marking',
  ] as const) {
    it(`has the ${effect} of an image of its own`, () => expectAsAlone(plugin, 'even', effect));
  }
});

describe.skipIf(!glModule)('a view at an odd offset on WebGL', { tags: ['medium'] }, () => {
  let plugin: HeadlessPluginContext;

  beforeAll(async () => {
    plugin = await HeadlessPluginContext.create({ gl: glModule! }, DefaultPluginSpec(), CanvasSize);
    await showPartialView(plugin, 'odd');
  });
  afterAll(() => plugin?.dispose());

  for (const effect of ['bloom', 'glow light'] as const) {
    it(`has the ${effect} of an image of its own`, () => expectAsAlone(plugin, 'odd', effect));
  }
});
