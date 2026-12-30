/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { createRequire } from 'node:module';
import { afterAll, beforeAll, describe, it } from 'vitest';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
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

const require = createRequire(import.meta.url);
let glModule: typeof import('gl') | undefined;
try {
  glModule = require('gl') as typeof import('gl');
  if (!glModule(1, 1)) glModule = undefined;
} catch {
  glModule = undefined;
}

// what `webgpu-room-light` tests of the WGSL shaders, of the GLSL ones
describe.skipIf(!glModule)('the light of a room on WebGL', { tags: ['medium'] }, () => {
  let plugin: HeadlessPluginContext;

  beforeAll(async () => {
    plugin = await HeadlessPluginContext.create({ gl: glModule! }, DefaultPluginSpec(), CanvasSize);
  });
  afterAll(() => plugin?.dispose());

  for (const [name, view] of Object.entries(RoomViews)) {
    it(`lights ${name}`, () => expectLitByRoom(plugin, view));
  }

  it('leaves what is not lit in its colors', () => expectUnlitDrawn(plugin));

  it('comes from where a panorama is shown', { tags: ['medium'] }, () => expectPanoramaShown(plugin));

  it('mirrors in a cap as something flat', { tags: ['medium'] }, () => expectCapsFlat(plugin));

  it('colors what surfaces reflect onto each other, by illumination', async (ctx) => {
    if (!(await expectReflectedOutdoors(plugin))) ctx.skip('no illumination on this WebGL context');
  });
});
