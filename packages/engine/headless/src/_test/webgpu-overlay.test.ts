/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, describe, expect, it } from 'vitest';
import { Sphere3D } from '@molstar/core/math/geometry';
import { Mat4, Vec2, Vec3 } from '@molstar/core/math/linear-algebra';
import { Color } from '@molstar/core/util/color';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { DefaultCanvas3DParams } from '@molstar/graphics/canvas3d/canvas3d';
import { DofParams } from '@molstar/graphics/canvas3d/passes/dof';
import type { PostprocessingProps } from '@molstar/graphics/canvas3d/passes/postprocessing';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { STYLIZED_POSTPROCESSING } from '@molstar/engine-headless/screenshot';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

/** one atom: its spacefill hides its ball-and-stick */
const Pdb = 'ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n';
const Size = 64;

function isRed([r, g, b]: number[]) {
  return r > 200 && g < 80 && b < 80;
}

/** plugins by canvas size, shared by the tests (their pipelines compiled once), and the props a test may change */
const plugins = new Map<number, Promise<{ plugin: HeadlessPluginContext; reset: () => void }>>();
async function createPlugin(size: number) {
  // a context of its own: a plugin a size, kept alive together (one drawing buffer a context, `own`)
  const plugin = await createWebGPUPlugin(
    DefaultPluginSpec(),
    { width: size, height: size },
    { own: true, multiSample: true },
  );
  await plugin.init();
  const canvas = plugin.canvas3d!;
  const { imagePass } = plugin.renderer;
  const camera = canvas.props.camera;
  const image = { overlay: imagePass.props.overlay, multiSample: imagePass.props.multiSample };
  return {
    plugin,
    reset: () => {
      canvas.setProps({ camera });
      imagePass.setProps(image);
    },
  };
}

/**
 * A plugin with the atom's spacefill and a red ball-and-stick inside it (`ballParams` added to its type params), on a
 * canvas of `size`, and what the tests ask of its canvas; `cleanup` removes the structure
 */
async function setup(size = Size, ballParams: { [k: string]: unknown } = {}) {
  if (!plugins.has(size)) plugins.set(size, createPlugin(size));
  const { plugin, reset } = await plugins.get(size)!;
  reset();
  const data = await plugin.builders.data.rawData({ data: Pdb, label: 'test' });
  const cleanup = () => plugin.build().delete(data.ref).commit();
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
  const model = await plugin.builders.structure.createModel(trajectory);
  const structure = await plugin.builders.structure.createStructure(model);
  const { representation } = plugin.builders.structure;
  const spacefill = (await representation.addRepresentation(structure, { type: 'spacefill' })).data!.repr;
  const ball = (
    await representation.addRepresentation(structure, {
      type: 'ball-and-stick',
      // inside the spacefill (size factor 1), several pixels wide
      typeParams: { sizeFactor: 0.8, ...ballParams },
      color: 'uniform',
      colorParams: { value: Color(0xff0000) },
    })
  ).data!.repr;
  const canvas = plugin.canvas3d!;
  const pixelRatio = canvas.graphics.pixelRatio;

  let time = now();
  /** the last pick's position */
  const pickPosition = Vec3();
  /** the representation picked at (x, y) in pixels of the canvas, after a drawn frame (the pick renders again after one) */
  const pickAt = async (x: number, y: number) => {
    canvas.commit(true);
    canvas.requestDraw();
    canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
    await canvas.graphics.resources.pending.whenReady();
    const pick = await canvas.asyncIdentify(Vec2.create(x / pixelRatio, y / pixelRatio))?.wait();
    Vec3.copy(pickPosition, pick ? pick.position : Vec3.create(NaN, NaN, NaN));
    return pick && canvas.getLoci(pick.id).repr;
  };
  const pickCenter = () => pickAt(size / 2, size / 2);
  // the camera as a new plugin's (another test's moved)
  canvas.requestCameraReset({ durationMs: 0 });
  // the pick's pipelines may compile after the frame's
  for (let i = 0; i < 20 && !(await pickCenter()); i++);
  /** an image with the overlay or without it */
  const image = async (overlay: boolean, postprocessing?: Partial<PostprocessingProps>) => {
    plugin.renderer.imagePass.setProps({ overlay });
    return plugin.getImageRaw({ width: size, height: size }, postprocessing);
  };
  /** the color at the center of an image */
  const centerColor = async (overlay: boolean, postprocessing?: Partial<PostprocessingProps>) => {
    const { data } = await image(overlay, postprocessing);
    const i = ((size / 2) * size + size / 2) * 4;
    return [data[i], data[i + 1], data[i + 2]];
  };
  return { plugin, canvas, spacefill, ball, pickAt, pickCenter, pickPosition, image, centerColor, cleanup };
}

/** The pixels of the center row of an image that are red */
function redWidth({ data, width, height }: { data: Uint8ClampedArray; width: number; height: number }) {
  let count = 0;
  const row = Math.floor(height / 2) * width * 4;
  for (let x = 0; x < width; ++x) {
    const i = row + x * 4;
    if (isRed([data[i], data[i + 1], data[i + 2]])) count += 1;
  }
  return count;
}

/** The pixels of the center row of an image that are part red: an edge's width, a few pixels sharp, more blurred */
function softWidth({ data, width, height }: { data: Uint8ClampedArray; width: number; height: number }) {
  let count = 0;
  const row = Math.floor(height / 2) * width * 4;
  for (let x = 0; x < width; ++x) {
    const i = row + x * 4;
    const redness = data[i] - (data[i + 1] + data[i + 2]) / 2;
    if (redness > 30 && !isRed([data[i], data[i + 1], data[i + 2]])) count += 1;
  }
  return count;
}

// a representation in the overlay layer is drawn and picked above the scene, is out of the scene's bounds, and is in
// images only when they ask for it
describe.skipIf(!WebGPU.module)('the overlay layer on WebGPU', () => {
  afterAll(async () => {
    for (const p of plugins.values()) (await p).plugin.dispose();
  });

  it('draws and picks above the scene, out of its bounds', { tags: ['medium'] }, async () => {
    const { plugin, canvas, spacefill, ball, pickCenter, pickPosition, centerColor, cleanup } = await setup();
    try {
      // in the scene, inside the spacefill: hidden, not picked
      expect(await pickCenter()).toBe(spacefill);
      expect(isRed(await centerColor(true))).toBe(false);
      const sceneSphere = Sphere3D.clone(canvas.boundingSphere);

      ball.setState({ layer: 'overlay' });
      canvas.update(ball);
      expect(await pickCenter()).toBe(ball);

      // behind the scene, beyond the camera's far plane: drawn and picked with the overlay's own planes
      const { position, target } = canvas.camera.state;
      const behind = Vec3.scale(Vec3(), Vec3.normalize(Vec3(), Vec3.sub(Vec3(), target, position)), 30);
      ball.setState({ transform: Mat4.fromTranslation(Mat4(), behind) });
      canvas.update(ball);
      expect(await pickCenter()).toBe(ball);
      expect(Vec3.distance(behind, target)).toBeGreaterThan(canvas.camera.far - Vec3.distance(position, target));
      // on the ball's surface, its radius 0.8 * 1.7
      expect(Vec3.distance(pickPosition, behind)).toBeGreaterThan(1.1);
      expect(Vec3.distance(pickPosition, behind)).toBeLessThan(1.45);
      // the scene's bounds stay
      expect(Sphere3D.equals(canvas.boundingSphere, sceneSphere)).toBe(true);

      // on top in images that ask for it: multi-sampled (the default), single sample, post-processed
      expect(isRed(await centerColor(true))).toBe(true);
      plugin.renderer.imagePass.setProps({ multiSample: { ...DefaultCanvas3DParams.multiSample, mode: 'off' } });
      expect(isRed(await centerColor(true))).toBe(true);
      expect(isRed(await centerColor(true, STYLIZED_POSTPROCESSING))).toBe(true);
      // screenshots leave it out by default
      expect(isRed(await centerColor(false))).toBe(false);

      // back in the scene, its bounds grow
      ball.setState({ layer: 'scene' });
      canvas.update(ball);
      canvas.commit(true);
      expect(canvas.boundingSphere.radius).toBeGreaterThan(sceneSphere.radius + 10);
    } finally {
      await cleanup();
    }
  });

  // the scene's depth applies per object by its occluded alpha: on top (1), depth tested (0), x-ray (between); the
  // pick follows the alpha a click needs
  it('applies the scene depth by occluded alpha', async () => {
    const { plugin, canvas, spacefill, ball, pickCenter, centerColor, cleanup } = await setup();
    try {
      plugin.renderer.imagePass.setProps({ multiSample: { ...DefaultCanvas3DParams.multiSample, mode: 'off' } });
      const sceneColor = await centerColor(true);
      ball.setState({ layer: 'overlay' });
      canvas.update(ball);
      const occlude = async (occludedAlpha: number) => {
        ball.setState({ occludedAlpha });
        canvas.update(ball);
        return { picked: await pickCenter(), color: await centerColor(true) };
      };

      let { picked, color } = await occlude(1);
      expect(picked).toBe(ball);
      expect(isRed(color)).toBe(true);

      // depth tested: the scene's
      ({ picked, color } = await occlude(0));
      expect(picked).toBe(spacefill);
      for (let i = 0; i < 3; ++i) expect(Math.abs(color[i] - sceneColor[i])).toBeLessThan(8);

      // x-ray: reddened, below the alpha a click needs
      ({ picked, color } = await occlude(0.25));
      expect(picked).toBe(spacefill);
      expect(color[0]).toBeGreaterThan(sceneColor[0] + 20);
      expect(isRed(color)).toBe(false);

      // in front of the scene: not occluded
      const { position, target } = canvas.camera.state;
      const front = Vec3.scale(Vec3(), Vec3.normalize(Vec3(), Vec3.sub(Vec3(), position, target)), 3);
      ball.setState({ transform: Mat4.fromTranslation(Mat4(), front) });
      canvas.update(ball);
      ({ picked, color } = await occlude(0));
      expect(picked).toBe(ball);
      expect(isRed(color)).toBe(true);
    } finally {
      await cleanup();
    }
  });

  // a transparent surface in front occludes as a click takes it: opaque enough to be picked, not fainter than that
  it('applies the scene depth of transparent objects opaque enough to be picked', async () => {
    const { plugin, canvas, spacefill, ball, pickCenter, centerColor, cleanup } = await setup();
    try {
      plugin.renderer.imagePass.setProps({ multiSample: { ...DefaultCanvas3DParams.multiSample, mode: 'off' } });
      ball.setState({ layer: 'overlay', occludedAlpha: 0 });
      canvas.update(ball);
      const seeThrough = async (alpha: number) => {
        await spacefill.createOrUpdate({ alpha }).run();
        canvas.update(spacefill);
        // a frame first: one held for what the update needs leaves the pick of the frame before
        await pickCenter();
        return { picked: await pickCenter(), color: await centerColor(true) };
      };

      // faint: not an occluder, so the ball is drawn and picked through it
      let { picked, color } = await seeThrough(0.2);
      expect(picked).toBe(ball);
      expect(isRed(color)).toBe(true);

      // picked itself: the ball behind it hidden, in the image and the pick
      ({ picked, color } = await seeThrough(0.8));
      expect(picked).toBe(spacefill);
      expect(isRed(color)).toBe(false);
    } finally {
      await cleanup();
    }
  });

  // shown again after the view moved without it: the depths it was last drawn over are of another view
  it('picks an object shown again, before a frame draws it, without the depths of an earlier view', async () => {
    const { plugin, canvas, spacefill, ball, pickCenter, cleanup } = await setup();
    const { postprocessing, multiSample } = canvas.props;
    const context = plugin.renderer.canvas3dContext!;
    const { transparency } = context.props;
    try {
      // blended and without effects a frame is drawn straight to the drawing buffer, its depth into no texture
      context.setProps({ transparency: 'blended' });
      canvas.setProps({
        postprocessing: { ...postprocessing, enabled: false, antialiasing: { name: 'off', params: {} } },
        multiSample: { ...multiSample, mode: 'off' },
      });
      await canvas.graphics.resources.pending.whenReady();
      ball.setState({ layer: 'overlay', occludedAlpha: 0 });
      canvas.update(ball);
      // behind the spacefill: hidden by the depths of this view
      expect(await pickCenter()).toBe(spacefill);

      // not drawn for a frame, in a view beside the spacefill, where it is then shown
      ball.setState({ visible: false });
      canvas.update(ball);
      const { position, target } = canvas.camera.state;
      const aside = Vec3.create(30, 0, 0);
      canvas.camera.setState(
        { position: Vec3.add(Vec3(), position, aside), target: Vec3.add(Vec3(), target, aside) },
        0,
      );
      expect(await pickCenter()).toBeUndefined();
      canvas.requestDraw();
      canvas.tick((now() + 1e6) as now.Timestamp, { isSynchronous: true });
      ball.setState({ visible: true, transform: Mat4.fromTranslation(Mat4(), aside) });
      canvas.update(ball);
      const ratio = canvas.graphics.pixelRatio;
      const pick = await canvas.asyncIdentify(Vec2.create(Size / 2 / ratio, Size / 2 / ratio))?.wait();
      expect(pick && canvas.getLoci(pick.id).repr).toBe(ball);
    } finally {
      context.setProps({ transparency });
      canvas.setProps({ postprocessing, multiSample });
      await cleanup();
    }
  });

  // a pick-only object (a hit area) is picked, with its position, but not drawn
  it('picks a pick-only object without drawing it', async () => {
    const { plugin, canvas, ball, pickCenter, pickPosition, centerColor, cleanup } = await setup();
    try {
      plugin.renderer.imagePass.setProps({ multiSample: { ...DefaultCanvas3DParams.multiSample, mode: 'off' } });
      ball.setState({ layer: 'overlay' });
      canvas.update(ball);
      expect(isRed(await centerColor(true))).toBe(true);
      const drawnAt = Vec3.clone(pickPosition);
      expect(await pickCenter()).toBe(ball);
      Vec3.copy(drawnAt, pickPosition);

      // on its render objects: a structure representation does not take `State.pickOnly` (shapes do)
      for (const o of ball.renderObjects) o.state.pickOnly = true;
      canvas.requestDraw();
      expect(await pickCenter()).toBe(ball);
      // on its surface: the pick's depth has it too
      expect(Vec3.distance(pickPosition, drawnAt)).toBeLessThan(0.05);
      expect(isRed(await centerColor(true))).toBe(false);
      // the canvas does not draw it either
      expect(isRed(await centerColor(false))).toBe(false);
    } finally {
      await cleanup();
    }
  });

  // with depth of field the scene is blurred and the overlay is drawn after it: its edges stay sharp
  it('keeps the overlay out of the depth of field blur', { tags: ['medium'] }, async () => {
    const { plugin, canvas, ball, image, cleanup } = await setup(128);
    try {
      plugin.renderer.imagePass.setProps({ multiSample: { ...DefaultCanvas3DParams.multiSample, mode: 'off' } });
      // in front of the atom, out of the focus at its center
      const { position, target } = canvas.camera.state;
      const front = Vec3.scale(Vec3(), Vec3.normalize(Vec3(), Vec3.sub(Vec3(), position, target)), 4);
      ball.setState({ transform: Mat4.fromTranslation(Mat4(), front) });
      canvas.update(ball);
      // a blur of 0.06 heights: about 8 pixels a side of 128
      const dof = {
        dof: { name: 'on', params: { ...PD.getDefaultValues(DofParams), blurReach: 0.06, focusRange: 1 } },
      } as const;
      const soft = async () => softWidth(await image(true, dof as Partial<PostprocessingProps>));

      const blurred = await soft();
      ball.setState({ layer: 'overlay' });
      canvas.update(ball);
      const sharp = await soft();
      // a few pixels of shaded and antialiased rim either side (7 measured), against a blur many pixels wide (19)
      expect(sharp).toBeLessThanOrEqual(9);
      expect(blurred).toBeGreaterThanOrEqual(sharp + 8);
    } finally {
      await cleanup();
    }
  });

  // a screen-sized mesh is as large on screen at any zoom: in images, and in the pick at its own scale (a quarter of
  // the canvas's pixels by default)
  it('keeps a screen-sized mesh at its size on screen', { tags: ['medium'] }, async () => {
    const size = 128;
    // 15 CSS pixels per unit
    const { plugin, canvas, ball, pickAt, image, cleanup } = await setup(size, {
      tryUseImpostor: false,
      quality: 'custom',
      detail: 3,
      screenSize: 15,
    });
    try {
      plugin.renderer.imagePass.setProps({ multiSample: { ...DefaultCanvas3DParams.multiSample, mode: 'off' } });
      canvas.setProps({ camera: { ...canvas.props.camera, mode: 'perspective' } });
      ball.setState({ layer: 'overlay' });
      canvas.update(ball);
      const pixelRatio = canvas.graphics.pixelRatio;
      // the camera reset to the scene first
      await pickAt(0, 0);
      const position = Vec3.clone(canvas.camera.state.position);
      const target = Vec3.clone(canvas.camera.state.target);

      const widths: number[] = [];
      for (const factor of [1, 3]) {
        const p = Vec3.scaleAndAdd(Vec3(), target, Vec3.sub(Vec3(), position, target), factor);
        canvas.camera.setState({ position: p }, 0);
        // an image first: frames wait while the props (the camera mode) are prepared
        const width = redWidth(await image(true));
        widths.push(width);
        // inside the ball and beside it (beyond the pick padding of a few pixels), in CSS pixels
        expect(await pickAt(size / 2 + 0.3 * width * pixelRatio, size / 2)).toBe(ball);
        expect(await pickAt(size / 2 + 0.9 * width * pixelRatio, size / 2)).not.toBe(ball);
        expect(Vec3.distance(canvas.camera.state.position, target)).toBeCloseTo(
          factor * Vec3.distance(position, target),
        );
      }
      // 15 pixels per unit: the radius of the ball's mesh (about 1.1 units) is 16 pixels
      expect(widths[0]).toBeGreaterThan(25 * pixelRatio);
      expect(Math.abs(widths[1] - widths[0])).toBeLessThanOrEqual(2);
    } finally {
      await cleanup();
    }
  });
});
