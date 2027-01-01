/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import { createSignatureProgramItem, type GlobalDefines, type ObjectSignature } from '../precompile.js';
import type { GraphicsRenderVariant } from '../render-item.js';
import { createWebGPUContext } from '../webgpu/context.js';
import { getTargetKey, type WebGPUTargetDescriptor } from '../webgpu/render-pass.js';
import { createStubDevice } from './stub-gpu.js';

const Globals: GlobalDefines = { dLightCount: 1, dColorMarker: true, dLinearColor: false, dEnvironment: 'off' };

const Plain: ObjectSignature = {
  type: 'mesh',
  merged: false,
  defines: { dGeometryType: 'mesh', dColorType: 'uniform', dXrayShaded: 'off' },
  linearTextures: [],
  doubleSided: false,
  hasReflection: false,
};

function withDefines(defines: ObjectSignature['defines'], linearTextures: string[] = []): ObjectSignature {
  return { ...Plain, defines: { ...Plain.defines, ...defines }, linearTextures };
}

/** How many programs `variant` of objects has: of one signature after the other, each with its globals */
function countPrograms(variant: GraphicsRenderVariant, objects: [ObjectSignature, Partial<GlobalDefines>?][]) {
  const device = createStubDevice();
  const modules = vi.spyOn(device, 'createShaderModule');
  const ctx = createWebGPUContext(device, { width: 16, height: 16 });
  const before = modules.mock.calls.length;
  const colorFormats: GPUTextureFormat[] = ['rgba8unorm'];
  const target: WebGPUTargetDescriptor = { key: getTargetKey(colorFormats), colorFormats, hasStencil: false };
  for (const [signature, globals] of objects) {
    const item = createSignatureProgramItem(ctx, signature, 'blended', { ...Globals, ...globals })!;
    ctx.resources.preparePipelines([{ item, variant, state: {}, target }]);
  }
  const count = modules.mock.calls.length - before;
  ctx.destroy();
  return count;
}

const Colored = withDefines({ dColorType: 'texture' });
const Overpainted = withDefines({ dOverpaint: true, dOverpaintType: 'texture' });
const Smoothed = withDefines({ dColorType: 'grid' }, ['tColorGrid']);

describe('the programs of a render variant on WebGPU', () => {
  it.each(['pick', 'depth', 'marking'] as const)('are shared by objects apart in their color alone: %s', (variant) => {
    expect(countPrograms(variant, [[Plain], [Colored], [Overpainted], [Smoothed]])).toBe(1);
    expect(countPrograms(variant, [[Plain], [Plain, { dLightCount: 2, dLinearColor: true }]])).toBe(1);
  });

  it('are of an object each where the variant shows what they are apart in', () => {
    expect(countPrograms('color', [[Plain], [Colored], [Overpainted], [Smoothed]])).toBe(4);
    expect(countPrograms('emissive', [[Plain], [Colored], [Overpainted], [Smoothed]])).toBe(4);
    const xray = withDefines({ dXrayShaded: 'on' });
    for (const variant of ['color', 'pick', 'depth', 'marking', 'emissive'] as const) {
      expect(countPrograms(variant, [[Plain], [xray]])).toBe(2);
    }
  });

  // a constant of the pipeline (`oClipObjectCount`), not a uniform as on WebGL
  it('are apart in the count of clip objects', () => {
    const clipped = (dClipObjectCount: number) => withDefines({ dClipObjects: true, dClipObjectCount });
    expect(countPrograms('pick', [[clipped(1)], [clipped(2)]])).toBe(2);
  });
});
