/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Color } from '@molstar/core/util/color';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Canvas3D } from '@molstar/graphics/canvas3d/canvas3d';
import {
  type CompositionLayerDraw,
  createCanvas3DComposition,
  LayerPoints,
} from '@molstar/graphics/canvas3d/composition';
import { DofParams } from '@molstar/graphics/canvas3d/passes/dof';
import type { SceneContext, VisualTestCase } from '../framework/test-case.js';
import { meshBox, shapeRepr, sphereGrid } from '../scenes/primitives.js';
import { createRawHost, facingSquare } from '../scenes/raw-host.js';
import { Impostor } from './geometry.js';

const Green = [0, 1, 0, 1];
const Red = [1, 0, 0, 1];
const Yellow = [1, 1, 0, 1];

/** the camera's target and the point `d` from it towards the camera (negative) or away (positive) */
function alongView(canvas: Canvas3D, d: number) {
  const { target, position } = canvas.camera;
  const direction = [0, 1, 2].map((i) => target[i] - position[i]);
  const length = Math.hypot(...direction);
  return [0, 1, 2].map((i) => target[i] + (direction[i] / length) * d);
}

/** the rgba at (x, y) of `image` */
function pixelOf(image: ImageData, x: number, y: number) {
  const i = (y * image.width + x) * 4;
  return Array.from(image.data.subarray(i, i + 4));
}

/** errors where the pixel at (x, y) is not within 8 levels of `rgb` */
function expectPixel(image: ImageData, x: number, y: number, rgb: number[], what: string) {
  const p = pixelOf(image, x, y);
  return rgb.some((v, i) => Math.abs(v - p[i]) > 8)
    ? [`${what}: (${p.join(', ')}) at ${x}, ${y}, expected ${rgb}`]
    : [];
}

/** A host's green plane through the center (`afterOpaque`): behind the sphere's front, seen through its transparency */
function opaqueLayer(ctx: SceneContext) {
  const composition = createCanvas3DComposition(ctx.canvas3d);
  const host = createRawHost(composition.raw);
  // the host's resources made on the shared context, between frames
  composition.invalidateState();
  const center = alongView(ctx.canvas3d, 0);
  composition.setLayer('afterOpaque', (draw) =>
    host.quad(draw, draw.camera.projectionView, facingSquare(center, draw.camera.view, 100), Green),
  );
  return [];
}

/** A host's labels (`point`): red before the box, yellow behind it (hidden by its depth) */
function labelLayer(point: 'afterScene' | 'afterChain') {
  return async (ctx: SceneContext) => {
    const composition = createCanvas3DComposition(ctx.canvas3d);
    const host = createRawHost(composition.raw);
    // the host's resources made on the shared context, between frames
    composition.invalidateState();
    // just off the faces (2.5 from the center): within the clip planes Mol* fits to the box's bounding sphere
    const front = alongView(ctx.canvas3d, -3.5);
    const back = alongView(ctx.canvas3d, 3.5);
    composition.setLayer(point, (draw) => {
      host.quad(draw, draw.camera.projectionView, facingSquare(back, draw.camera.view, 2), Yellow);
      host.quad(draw, draw.camera.projectionView, facingSquare(front, draw.camera.view, 1), Red);
    });
    return [];
  };
}

/** The pixels of `bitmap` */
function readBitmap(bitmap: ImageBitmap) {
  const canvas = new OffscreenCanvas(bitmap.width, bitmap.height);
  const context = canvas.getContext('2d')!;
  context.drawImage(bitmap, 0, 0);
  return context.getImageData(0, 0, bitmap.width, bitmap.height);
}

/**
 * The host's calls at every point leave the state changed where Mol* caches it (WebGL): the frame drawn with them, and
 * the next one without, the same bytes as Mol*'s own frame; the hand-over state as documented. Images by `transfer`
 */
async function stateReset(ctx: SceneContext) {
  const { canvas3d } = ctx;
  const composition = createCanvas3DComposition(canvas3d);
  const host = createRawHost(composition.raw);
  // the host's resources made on the shared context, between frames
  composition.invalidateState();
  const errors: string[] = [];
  const frame = async () => {
    await ctx.graphics.resources.pending.whenReady();
    canvas3d.requestDraw();
    canvas3d.tick(now(), { isSynchronous: true });
    // in the task of the frame: the drawing buffer's image until it is presented
    const bitmap = await composition.transfer();
    await ctx.graphics.waitForGpuCommandsComplete();
    return readBitmap(bitmap);
  };
  const differ = (a: ImageData, b: ImageData) => {
    let count = 0;
    for (let i = 0; i < a.data.length; ++i) if (a.data[i] !== b.data[i]) count += 1;
    return count;
  };
  try {
    const solo = await frame();
    const trash = (draw: CompositionLayerDraw) => errors.push(...host.trash(draw));
    for (const point of LayerPoints) composition.setLayer(point, trash);
    const trashed = await frame();
    for (const point of LayerPoints) composition.setLayer(point, undefined);
    const next = await frame();
    const a = differ(solo, trashed);
    const b = differ(solo, next);
    if (a > 0) errors.push(`the frame with the host's calls: ${a} bytes differ from Mol*'s own`);
    if (b > 0) errors.push(`the frame after the host's calls: ${b} bytes differ from Mol*'s own`);
  } finally {
    composition.dispose();
  }
  return errors;
}

// a blur 16 pixels at 256, sharp only near the focus
const StrongDof = {
  name: 'on',
  params: { ...PD.getDefaultValues(DofParams), blurReach: 0.0625, focusRange: 1 },
} as const;

const transparentSphere = async () => [
  await shapeRepr('sphere', sphereGrid(1, 0), { colors: [Color(0x377eb8)], size: 4, props: { alpha: 0.5 } }),
];
const grayBox = async () => [await shapeRepr('box', meshBox(5), { colors: [Color(0x999999)] })];

/** the plane in the corners, green */
const planeInCorners = (image: ImageData) => expectPixel(image, 4, 4, [0, 255, 0], 'the plane in the corner');
/** the red label over the center */
const labelInCenter = (image: ImageData) =>
  expectPixel(image, image.width >> 1, image.height >> 1, [255, 0, 0], 'the label before the box');

export const CompositionCases: VisualTestCase[] = [
  ...(['blended', 'wboit', 'dpoit'] as const).map(
    (transparency): VisualTestCase => ({
      id: `composition/after-opaque/${transparency}`,
      description: `A host's green plane through a transparent sphere (raw ${transparency === 'blended' ? '' : `${transparency}, `}API, after the opaque pass): seen through the sphere's front, hidden by nothing behind.`,
      tags: ['composition'],
      isolate: true,
      capture: 'canvas',
      contextProps: { transparency },
      requires: Impostor,
      scene: transparentSphere,
      interact: async (ctx) => opaqueLayer(ctx),
      checkImage: planeInCorners,
    }),
  ),
  {
    id: 'composition/after-opaque/multi-sample',
    description:
      "The host's plane under multi-sampling: drawn per sample with its jittered camera, its edge antialiased.",
    tags: ['composition'],
    isolate: true,
    capture: 'canvas',
    canvasProps: { multiSample: { mode: 'on', sampleLevel: 2 } },
    requires: Impostor,
    scene: transparentSphere,
    interact: async (ctx) => opaqueLayer(ctx),
    checkImage: planeInCorners,
  },
  {
    id: 'composition/after-opaque/illumination',
    description:
      "The host's plane under illumination: in its transparent layer, composited over the trace and depth-tested against it (no shadows on it).",
    tags: ['composition'],
    isolate: true,
    capture: 'canvas',
    canvasProps: { illumination: { enabled: true, maxIterations: 3 } },
    requires: Impostor,
    scene: transparentSphere,
    interact: async (ctx) => opaqueLayer(ctx),
    checkImage: planeInCorners,
  },
  {
    id: 'composition/after-chain/labels',
    description:
      "A host's labels after the chain, depth-tested against the box: the red one before it shown, the yellow one behind it hidden.",
    tags: ['composition'],
    isolate: true,
    capture: 'canvas',
    scene: grayBox,
    interact: labelLayer('afterChain'),
    checkImage: labelInCenter,
  },
  {
    id: 'composition/after-scene/dof',
    description:
      "A host's labels after the image stage under strong DOF: sharp, the box blurred; the yellow one hidden.",
    tags: ['composition'],
    isolate: true,
    capture: 'canvas',
    canvasProps: { postprocessing: { dof: StrongDof } },
    scene: grayBox,
    interact: labelLayer('afterScene'),
    checkImage: labelInCenter,
  },
  {
    id: 'composition/state-reset',
    description:
      "A host changing every cached GL state at each point: Mol*'s frame with it, and after it, the same bytes as its own (`transfer`); the hand-over state as documented.",
    tags: ['composition'],
    capture: 'canvas',
    scene: grayBox,
    interact: stateReset,
  },
];
