/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { expect } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Color } from '@molstar/core/util/color';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { EveryLoci } from '@molstar/model/model/loci';
import {
  BloomParams,
  DofParams,
  GlowLightParams,
  OutlineParams,
  SsaoMultiScaleParams,
  SsaoParams,
} from '@molstar/graphics/canvas3d/passes/params';
import type { PostprocessingProps } from '@molstar/graphics/canvas3d/passes/postprocessing';
import type { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { addAtoms, addMoreAtoms, comeCloser, createTicks, Cup } from './traced-light.js';

// A view that fills part of a canvas looks as an image of the view alone: an effect that works out positions from its
// target's pixels takes the view's place in the target into account (graphics spec, effects.md §5). Tested on each
// backend, the shaders being written twice (`webgl-partial-view`, `webgpu-partial-view`).

/** The canvas, in pixels */
export const CanvasSize = { width: 256, height: 128 };

/**
 * The views: `even` in the canvas' top right corner, at multiples of 64 pixels, as occlusion's noise and depth levels go
 * by the canvas' pixels and are there those of an image of the view; `odd` off every coarser grid, of odd sizes
 */
const Views = {
  even: { x: 192, y: 0, width: 64, height: 64 },
  odd: { x: 155, y: 29, width: 75, height: 61 },
};

/**
 * The most pixels that may differ. At an odd offset an atom's edge falls otherwise at one pixel, without any effect too;
 * with grids that start at the canvas' corner 32 to 40 differ of bloom, 183 to 220 of the glow light
 */
const Differing = { even: 0, odd: 8 };

const Off = { name: 'off', params: {} } as const;
const None = {
  occlusion: Off,
  shadow: Off,
  outline: Off,
  dof: Off,
  bloom: Off,
  glowLight: Off,
  antialiasing: Off,
  sharpening: Off,
};

/** The effects, each alone; their lengths by the atoms' size */
const Effects = {
  occlusion: { occlusion: { name: 'on', params: { ...PD.getDefaultValues(SsaoParams), distance: 4 } } },
  'multi-scale occlusion': {
    occlusion: {
      name: 'on',
      params: {
        ...PD.getDefaultValues(SsaoParams),
        multiScale: { name: 'on', params: PD.getDefaultValues(SsaoMultiScaleParams) },
      },
    },
  },
  outlines: { outline: { name: 'on', params: PD.getDefaultValues(OutlineParams) } },
  shadows: { shadow: { name: 'on', params: { steps: 8, maxDistance: 4, tolerance: 0.35 } } },
  'depth of field': {
    dof: { name: 'on', params: { ...PD.getDefaultValues(DofParams), blurReach: 0.05, focusRange: 2 } },
  },
  bloom: { bloom: { name: 'on', params: { ...PD.getDefaultValues(BloomParams), reach: 0.2 } } },
  'glow light': { glowLight: { name: 'on', params: PD.getDefaultValues(GlowLightParams) } },
  // every atom highlighted, some cut off by the view's sides
  marking: {},
} satisfies Record<string, Partial<PostprocessingProps>>;

export type PartialViewEffect = keyof typeof Effects;

/** Atoms in the view of part of `plugin`'s canvas (of `CanvasSize`), one of them glowing in the `odd` view */
export async function showPartialView(plugin: HeadlessPluginContext, at: keyof typeof Views) {
  await addAtoms(plugin, Cup);
  if (at === 'odd') await addMoreAtoms(plugin, [{ position: [0, 0, 2.6], color: Color(0xff8040) }], { emissive: 1 });
  const View = Views[at];
  const canvas = plugin.canvas3d!;
  const multiSample = { ...canvas.props.multiSample, mode: 'off' as const };
  const helper = { ...canvas.props.camera.helper, axes: Off };
  const { width, height } = CanvasSize;
  canvas.setProps({
    viewport: {
      name: 'relative-frame',
      params: { x: View.x / width, y: View.y / height, width: View.width / width, height: View.height / height },
    },
    camera: { ...canvas.props.camera, mode: 'perspective', helper },
    multiSample,
  });
  canvas.handleResize();
  comeCloser(plugin);
  plugin.renderer.imagePass.setProps({ multiSample });
}

/** The view drawn with `effect` is the image of its size, and shows the effect */
export async function expectAsAlone(plugin: HeadlessPluginContext, at: keyof typeof Views, effect: PartialViewEffect) {
  const canvas = plugin.canvas3d!;
  const { frame, warmUp } = createTicks(plugin);
  const { x, y, width, height } = Views[at];
  const target = canvas.graphics.createDrawTarget();
  const draw = async (effects: Partial<PostprocessingProps>) => {
    canvas.setProps({ postprocessing: { ...canvas.props.postprocessing, enabled: true, ...None, ...effects } });
    await warmUp();
    await frame(true);
    return canvas.graphics.readRenderTarget(target, x, y, width, height);
  };
  const plain = await draw({});
  const marked = effect === 'marking';
  if (marked) canvas.mark({ loci: EveryLoci }, MarkerAction.Highlight);
  const view = await draw(Effects[effect]);
  expect(canvas.camera.viewport).toEqual(Views[at]);
  const { data: image } = await plugin.getImageRaw({ width, height });
  if (marked) canvas.mark({ loci: EveryLoci }, MarkerAction.RemoveHighlight);

  /** the pixels of `a` that differ from `b`'s by more than rounding */
  const differing = (a: ArrayLike<number>, b: ArrayLike<number>) => {
    let pixels = 0;
    for (let i = 0; i < width * height * 4; i += 4) {
      if ([0, 1, 2].some((c) => Math.abs(a[i + c] - b[i + c]) > 2)) pixels += 1;
    }
    return pixels;
  };
  // from 219, of shadows, up
  expect(differing(view, plain)).toBeGreaterThan(100);
  // without `getTargetProjection` 1,170 of occlusion, 1,160 of multi-scale occlusion, 380 of outlines; 26 of marking
  // with its mask read past the view
  expect(differing(view, image)).toBeLessThanOrEqual(Differing[at]);
}
