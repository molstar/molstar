/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { createRequire } from 'node:module';
import { describe, expect, it } from 'vitest';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { effectProps } from '@molstar/graphics/canvas3d/canvas3d';
import { HeadlessPluginContext } from '@molstar/plugin-headless/context';
import { DefaultPluginSpec } from '@molstar/plugin/default-spec';
import {
  DefaultShaderBackgroundPresets,
  getShaderBackgroundState,
  ShaderBackgroundEffect,
  type ShaderBackgroundProps,
  type ShaderBackgroundValues,
} from '@molstar/shader-backgrounds-extension';

// The shader background on WebGL (the native backend, `gl`: medium, skipped without it): every preset's GLSL compiles,
// a GLSL error is shown in the user's line

const require = createRequire(import.meta.url);
let glModule: typeof import('gl') | undefined;
try {
  glModule = require('gl') as typeof import('gl');
  glModule(1, 1)?.getExtension('STACKGL_destroy_context')?.destroy();
} catch {
  glModule = undefined;
}

const Defaults = PD.getDefaultValues(
  (ShaderBackgroundEffect.param as PD.Mapped<any>).map('on').params as PD.Params,
) as ShaderBackgroundValues;
const on = (p: Partial<ShaderBackgroundValues>): ShaderBackgroundProps => ({
  name: 'on',
  params: { ...Defaults, animate: false, ...p },
});

describe('the shader background on WebGL', () => {
  (glModule ? it : it.skip)(
    "compiles every preset's GLSL; an error in the user's line",
    { tags: ['medium'], timeout: 120_000 },
    async () => {
      const plugin = new HeadlessPluginContext({ gl: glModule! }, DefaultPluginSpec(), { width: 32, height: 32 }, {});
      try {
        await plugin.init();
        plugin.canvas3dEffects.add(ShaderBackgroundEffect);
        const canvas = plugin.canvas3d!;
        const graphics = canvas.graphics;
        const draw = async (value: ShaderBackgroundProps) => {
          canvas.setProps(effectProps(ShaderBackgroundEffect, value));
          for (let i = 0; i < 4; ++i) {
            canvas.requestDraw();
            canvas.tick(now(), { isSynchronous: true });
            await graphics.resources.pending.whenReady();
          }
          return getShaderBackgroundState(graphics);
        };
        for (const preset of DefaultShaderBackgroundPresets) {
          const state = await draw(on({ source: { name: 'preset', params: { id: preset.id } } }));
          expect(state.state === 'error' ? state.errors : state.state, preset.id).toBe('ready');
        }
        const failed = await draw(
          on({
            source: {
              name: 'custom',
              params: { glsl: 'vec4 background(BackgroundInput i) {\n    return vec4(missing);\n}', wgsl: '' },
            },
          }),
        );
        expect(failed.state).toBe('error');
        if (failed.state === 'error') expect(failed.errors.some((e) => e.line === 2)).toBe(true);
      } finally {
        plugin.dispose();
      }
    },
  );
});
