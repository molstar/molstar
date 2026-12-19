/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { createRequire } from 'node:module';
import { describe, expect, it } from 'vitest';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { effectProps } from '@molstar/graphics/canvas3d/canvas3d';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import {
  createShaderBackgroundEffect,
  DefaultShaderBackgroundPresets,
  getShaderBackgroundState,
  ShaderBackgroundEffect,
  type ShaderBackgroundProps,
  type ShaderBackgroundValues,
} from '@molstar/shader-backgrounds-extension';

// The shader background on WebGL (the native backend, `gl`: medium, skipped without it): every preset's GLSL compiles,
// a GLSL error of an app's preset is shown in its line

const require = createRequire(import.meta.url);
let glModule: typeof import('gl') | undefined;
try {
  glModule = require('gl') as typeof import('gl');
  glModule(1, 1)?.getExtension('STACKGL_destroy_context')?.destroy();
} catch {
  glModule = undefined;
}

/** An app's own effect, its list with a preset whose GLSL fails on its second line */
const AppEffect = createShaderBackgroundEffect([
  ...DefaultShaderBackgroundPresets,
  {
    id: 'broken',
    label: 'Broken',
    glsl: 'vec4 background(BackgroundInput i) {\n    return vec4(missing);\n}',
    wgsl: 'fn background(i: BackgroundInput) -> vec4<f32> {\n    return vec4<f32>(1.0);\n}',
  },
]);

const Defaults = PD.getDefaultValues(
  (ShaderBackgroundEffect.param as PD.Mapped<any>).map('on').params as PD.Params,
) as ShaderBackgroundValues;
/** the value of the effect on: `preset` by its id, its params' values `presetParams` (their defaults where not given) */
type OnValues = Omit<Partial<ShaderBackgroundValues>, 'preset'> & {
  preset?: string;
  presetParams?: Record<string, unknown>;
};
const on = ({ preset, presetParams, ...p }: OnValues): ShaderBackgroundProps => ({
  name: 'on',
  params: {
    ...Defaults,
    animate: false,
    ...p,
    ...(preset === undefined ? {} : { preset: { name: preset, params: presetParams ?? {} } }),
  },
});

describe('the shader background on WebGL', () => {
  (glModule ? it : it.skip)(
    "compiles every preset's GLSL; an app's preset's error in its line",
    { tags: ['medium'], timeout: 120_000 },
    async () => {
      const plugin = new HeadlessPluginContext({ gl: glModule! }, DefaultPluginSpec(), { width: 32, height: 32 }, {});
      try {
        await plugin.init();
        plugin.canvas3dEffects.add(AppEffect);
        const canvas = plugin.canvas3d!;
        const graphics = canvas.graphics;
        const draw = async (value: ShaderBackgroundProps) => {
          canvas.setProps(effectProps(AppEffect, value));
          for (let i = 0; i < 4; ++i) {
            canvas.requestDraw();
            canvas.tick(now(), { isSynchronous: true });
            await graphics.resources.pending.whenReady();
          }
          return getShaderBackgroundState(graphics, value);
        };
        for (const preset of DefaultShaderBackgroundPresets) {
          const state = await draw(on({ preset: preset.id }));
          expect(state.state === 'error' ? state.errors : state.state, preset.id).toBe('ready');
        }
        const failed = await draw(on({ preset: 'broken' }));
        expect(failed.state).toBe('error');
        if (failed.state === 'error') expect(failed.errors.some((e) => e.line === 2)).toBe(true);
      } finally {
        plugin.dispose();
      }
    },
  );
});
