/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { expect, vi } from 'vitest';
import { createHdr, createHdrPanorama } from '@molstar/test-harness/hdr';
import { arraySum } from '@molstar/core/util/array';
import { Asset } from '@molstar/core/util/assets';
import { Color } from '@molstar/core/util/color';
import { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { DefaultCanvas3DParams } from '@molstar/graphics/canvas3d/canvas3d';
import {
  type EnvironmentSource,
  EnvironmentSources,
  forEachTexel,
} from '@molstar/graphics/gl/renderer/environment-light';
import { getLightIntensities, type RendererProps } from '@molstar/graphics/gl/renderer';
import type { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { castReflected, createAtomRays, spherePoint } from './exact-light.js';
import {
  addAtoms,
  type Atom,
  type AtomDrawing,
  Bowl,
  Coarse,
  comeCloser,
  createTicks,
  traceAtoms,
  Unlit,
} from './traced-light.js';

// A ball lit by nothing but a room (graphics spec, environment.md), against the room's light itself: gathered from all
// around for a matte ball, looked up where it is mirrored for one of metal, without the numbers and the texture that the
// shaders have it as; the same for images as light, against what they were made of. The shaders are written twice (GLSL, WGSL), tested on each backend (`webgl-room-light`,
// `webgpu-room-light`).

type Room = keyof typeof EnvironmentSources;
type Environment = RendererProps['environment'];
type RoomParams = Extract<Environment, { name: 'studio' }>['params'];
type Background = (typeof DefaultCanvas3DParams)['postprocessing']['background'];

/** The canvas, in pixels */
export const CanvasSize = { width: 128, height: 128 };

export interface RoomView {
  /** one of the rooms, or `Outside` as a panorama's file or as the skybox shown, turned as `params` say */
  readonly room: Room | 'image' | 'skybox';
  readonly material: 'matte' | 'metal';
  /** of metal, that of a mirror by default */
  readonly roughness?: number;
  readonly params?: Partial<RoomParams>;
  /** display values by default */
  readonly colorSpace?: RendererProps['colorSpace'];
  /** seen from +x, not from +z */
  readonly fromSide?: boolean;
  /** the direction in the room of a direction in view space, the same by default */
  readonly toRoom?: (d: Vec3) => Vec3;
}

/** From view space to the room where that is turned by 90° about y, or fixed to a scene seen from +x */
export const Turned = (d: Vec3) => Vec3.create(d[2], d[1], -d[0]);

export const RoomViews: Record<string, RoomView> = {
  'a matte ball': { room: 'studio', material: 'matte' },
  'a ball of metal': { room: 'studio', material: 'metal' },
  'a ball of rough metal': { room: 'studio', material: 'metal', roughness: 0.5, colorSpace: 'linear' },
  'a matte ball outdoors': { room: 'sky', material: 'matte' },
  'a ball of metal outdoors': { room: 'sky', material: 'metal' },
  'a matte ball in linear light': { room: 'studio', material: 'matte', colorSpace: 'linear' },
  'a ball of metal in linear light': { room: 'studio', material: 'metal', colorSpace: 'linear' },
  'by a turned room': {
    room: 'studio',
    material: 'matte',
    params: { rotation: { x: 0, y: 90, z: 0 }, reflections: false },
    toRoom: Turned,
  },
  'from the same side of the scene': {
    room: 'studio',
    material: 'metal',
    params: { fixedTo: 'scene' },
    fromSide: true,
    toRoom: Turned,
  },
  'a matte ball by an image': { room: 'image', material: 'matte' },
  'a ball of metal by an image, from the same side of the scene': {
    room: 'image',
    material: 'metal',
    fromSide: true,
    toRoom: Turned,
  },
  'a ball of metal by the skybox shown, turned with it': {
    room: 'skybox',
    material: 'metal',
    params: { rotation: { x: 0, y: 90, z: 0 } },
    toRoom: Turned,
  },
};

/** Light to make images of, brighter than white: blue in front, a red lamp up right, another color to each side */
const Outside: EnvironmentSource = (out, x, y, z) => {
  const lamp = Math.max((x + y + z) / Math.sqrt(3), 0) ** 20 * 30;
  out[0] = 4 + 2 * x + lamp;
  out[1] = 4 + 3 * y + lamp / 3;
  out[2] = 4 + 3 * z + lamp / 6;
};

const createFile = (name: string, bytes: Uint8Array) => Asset.File(new File([bytes as Uint8Array<ArrayBuffer>], name));

/** `Outside` as the props have it: the environment, and the background that is its image where it is the skybox */
function createImages(room: 'image' | 'skybox', params: Partial<RoomParams>) {
  const { rotation, saturation, reflections } = { ...DefaultRoomParams, ...params };
  const c = new Float64Array(3);
  const getLight = (x: number, y: number, z: number) => {
    Outside(c, x, y, z);
    return [c[0], c[1], c[2]] as const;
  };
  if (room === 'image') {
    const source = { name: 'file' as const, params: createFile('outside.hdr', createHdrPanorama(512, getLight)) };
    const environment: Environment = {
      name: 'image',
      params: { source, fixedTo: 'scene', rotation, saturation, reflections },
    };
    return { environment };
  }
  const size = 128;
  const faces: ReturnType<typeof getLight>[] = [];
  forEachTexel(size, (x, y, z) => faces.push(getLight(x, y, z)));
  const [px, nx, py, ny, pz, nz] = Array.from({ length: 6 }, (_, f) =>
    createFile(
      `face-${f}.hdr`,
      createHdr(size, size, (x, y) => faces[(f * size + y) * size + x]),
    ),
  );
  const background: Background = {
    variant: {
      name: 'skybox',
      params: {
        faces: { name: 'files', params: { px, nx, py, ny, pz, nz } },
        rotation,
        blur: 0,
        opacity: 1,
        saturation: 0,
        lightness: 0,
      },
    },
  };
  return { environment: { name: 'skybox', params: { saturation, reflections } } as Environment, background };
}

const Ball: Atom = { position: [0, 0, 0], color: Color(0xffffff) };
/** Bright enough to tell, what is brightest in the image (a lamp of the studio that metal mirrors) below white */
const AmbientIntensities = { matte: 0.5, metal: 0.1 };
const Directions = 4096;

/** What a room brings from `direction`, of a mean of 1 */
function createRoom(source: EnvironmentSource) {
  const light = new Float64Array(3);
  const from = (out: Vec3, d: Vec3) => {
    source(light, d[0], d[1], d[2]);
    return Vec3.set(out, light[0], light[1], light[2]);
  };
  const directions = Array.from({ length: Directions }, (_, i) => spherePoint(Vec3(), i, Directions));
  const lights = directions.map((d) => from(Vec3(), d));
  const mean = lights.reduce((sum, l) => sum + (l[0] + l[1] + l[2]) / 3, 0) / Directions;
  for (const l of lights) Vec3.scale(l, l, 1 / mean);
  /** what a surface of `normal` gets, over pi; from about where it mirrors, `normal`, by the GGX lobe of `roughness` */
  const gather = (out: Vec3, normal: Vec3, roughness = 1) => {
    Vec3.set(out, 0, 0, 0);
    const a2 = roughness ** 4;
    let weights = 0;
    for (let i = 0; i < Directions; ++i) {
      const facing = Vec3.dot(normal, directions[i]);
      if (facing <= 0) continue;
      const w = facing / (((1 + facing) / 2) * (a2 - 1) + 1) ** 2;
      weights += w;
      Vec3.scaleAndAdd(out, out, lights[i], w);
    }
    return Vec3.scale(out, out, 1 / weights);
  };
  return { gather, from: (out: Vec3, d: Vec3) => Vec3.scale(out, from(out, d), 1 / mean) };
}

const DefaultRoomParams: RoomParams = {
  fixedTo: 'camera',
  rotation: { x: 0, y: 0, z: 0 },
  saturation: 1,
  reflections: true,
};

const encodeDisplay = (v: Vec3) => Vec3.set(v, v[0] ** (1 / 2.2), v[1] ** (1 / 2.2), v[2] ** (1 / 2.2));
const encode = (v: number) => (v <= 0.0031308 ? 12.92 * v : 1.055 * v ** (1 / 2.4) - 0.055);

/** How far the pixels of a ball in a room are off the light there, of 255, and how far they would be in an even light */
async function getOffRoom(plugin: HeadlessPluginContext, view: RoomView) {
  const { room, material, params, colorSpace = 'display', fromSide, toRoom = (d: Vec3) => d } = view;
  const roughness = view.roughness ?? 0;
  const isImage = room === 'image' || room === 'skybox';
  const { environment, background = { variant: { name: 'off' as const, params: {} } } } = isImage
    ? createImages(room, params ?? {})
    : { environment: { name: room, params: { ...DefaultRoomParams, ...params } } };
  const metal = material === 'metal';
  const ambientIntensity = AmbientIntensities[material];
  await plugin.clear();
  await addAtoms(plugin, [Ball], { material: { metalness: +metal, roughness: metal ? roughness : 1, bumpiness: 0 } });
  const canvas = plugin.canvas3d!;
  const { renderer } = DefaultCanvas3DParams;
  canvas.setProps({
    camera: { ...canvas.props.camera, mode: 'perspective' },
    cameraFog: { name: 'off', params: {} },
    multiSample: { ...canvas.props.multiSample, mode: 'off' },
    postprocessing: { ...canvas.props.postprocessing, enabled: false, background },
    renderer: {
      ...renderer,
      light: [],
      ambientIntensity,
      colorSpace,
      environment,
    },
  });
  canvas.handleResize();
  canvas.requestCameraReset({ durationMs: 0 });
  comeCloser(plugin);
  // (each view says from where: the last one's side is kept by a reset)
  const { position, target } = canvas.camera.state;
  const distance = Vec3.distance(position, target);
  const toCamera = fromSide ? Vec3.create(distance, 0, 0) : Vec3.create(0, 0, distance);
  canvas.camera.setState({ position: Vec3.add(Vec3(), target, toCamera), up: Vec3.create(0, 1, 0) }, 0);
  const { frame, warmUp } = createTicks(plugin);
  await warmUp();
  await canvas.graphics.resources.pending.whenReady();
  await frame(true);
  const { width, height } = CanvasSize;
  const image = await canvas.graphics.readRenderTarget(canvas.graphics.createDrawTarget(), 0, 0, width, height);

  const { gather, from } = createRoom(isImage ? Outside : EnvironmentSources[room]);
  const linear = canvas.props.renderer.colorSpace === 'linear';
  const { ambient } = getLightIntensities(ambientIntensity, [], canvas.props.renderer.colorSpace);
  // light is encoded for colors in display values, the mean of what surfaces get kept
  let mean = 1;
  if (!linear) {
    mean = 0;
    const d = Vec3();
    for (let i = 0; i < 128; ++i) {
      const e = encodeDisplay(gather(Vec3(), spherePoint(d, i, 128)));
      mean += (e[0] + e[1] + e[2]) / 3 / 128;
    }
  }
  const rays = createAtomRays(canvas.camera, [Ball]);
  const off: number[] = [];
  const offEven: number[] = [];
  const light = Vec3();
  const rest = Vec3();
  for (let y = 1; y < height; y += 3) {
    for (let x = 1; x < width; x += 3) {
      const point = rays.getPoint(x, y);
      if (!point) continue;
      const { normal, position } = point;
      const toViewer = Vec3.normalize(Vec3(), Vec3.negate(Vec3(), position));
      const facing = Vec3.dot(normal, toViewer);
      // (seen at a slant a pixel shows much of the ball)
      if (facing < 0.4) continue;
      if (metal) {
        const mirrored = toRoom(Vec3.sub(Vec3(), Vec3.scale(Vec3(), normal, 2 * facing), toViewer));
        if (roughness) {
          gather(light, mirrored, roughness);
          gather(rest, toRoom(normal));
          // of white metal, once scattered (the shaders' `DFGApprox`); the rest of its light comes from all around
          const once = 1 - 0.55 * roughness;
          Vec3.add(light, Vec3.scale(light, light, once), Vec3.scale(rest, rest, 1 - once));
        } else {
          from(light, mirrored);
        }
      } else {
        gather(light, toRoom(normal));
      }
      if (!linear) encodeDisplay(light);
      const i = (y * width + x) * 4;
      for (let c = 0; c < 3; ++c) {
        const show = (v: number) => {
          const shown = linear ? encode(ambient * v) : (ambient * v) / mean;
          return Math.abs(Math.min(shown, 1) * 255 - image[i + c]);
        };
        off.push(show(light[c]));
        offEven.push(show(mean));
      }
    }
  }
  return { off, offEven, linear };
}

const getMean = (a: number[]) => arraySum(a) / a.length;

async function readCanvas(plugin: HeadlessPluginContext) {
  const { frame, warmUp } = createTicks(plugin);
  await warmUp();
  await frame(true);
  const { graphics } = plugin.canvas3d!;
  return graphics.readRenderTarget(graphics.createDrawTarget(), 0, 0, CanvasSize.width, CanvasSize.height);
}

/** `atoms` filling the canvas, in nothing but the light of the studio, turned for a lamp to be behind the camera */
async function showInStudio(plugin: HeadlessPluginContext, atoms: Atom[], typeParams: AtomDrawing['typeParams']) {
  await plugin.clear();
  await addAtoms(plugin, atoms, typeParams);
  const canvas = plugin.canvas3d!;
  const params = { ...DefaultRoomParams, rotation: { x: 20, y: 325, z: 0 } };
  canvas.setProps({
    camera: { ...canvas.props.camera, mode: 'perspective' },
    cameraFog: { name: 'off', params: {} },
    multiSample: { ...canvas.props.multiSample, mode: 'off' },
    postprocessing: { ...canvas.props.postprocessing, enabled: false },
    renderer: {
      ...DefaultCanvas3DParams.renderer,
      light: [],
      ambientIntensity: 0.4,
      environment: { name: 'studio', params },
    },
  });
  canvas.handleResize();
  canvas.requestCameraReset({ durationMs: 0 });
  comeCloser(plugin);
}

/** An unlit ball in a room has its color, wherever the light comes from */
export async function expectUnlitDrawn(plugin: HeadlessPluginContext) {
  const color = Color(0x4080c0);
  await showInStudio(plugin, [{ position: [0, 0, 0], color }], Unlit);
  const pixels = await readCanvas(plugin);
  const inside: number[] = [];
  const { width, height } = CanvasSize;
  for (let y = 0; y < height; y += 4) {
    for (let x = 0; x < width; x += 4) {
      if (Math.hypot(x - width / 2, y - height / 2) < width / 4) inside.push((y * width + x) * 4);
    }
  }
  for (const i of inside) expect(Array.from(pixels.subarray(i, i + 3))).toEqual(Color.toRgb(color));
}

/** What cuts a ball of metal open is flat: it mirrors the same whatever surface is behind it */
export async function expectCapsFlat(plugin: HeadlessPluginContext) {
  const material = { metalness: 1, roughness: 0.2, bumpiness: 0 };
  const interior = { color: Color(0xffffff), colorStrength: 1, substance: material, substanceStrength: 1 };
  const images: Uint8Array[] = [];
  // (small, for the normals behind to change much over a pixel; no normals between those of its triangles, or some)
  for (const flatShaded of [true, false]) {
    await showInStudio(plugin, [Ball], { ...Coarse, flatShaded, material, solidInterior: true, interior });
    const { camera } = plugin.canvas3d!;
    camera.setState({ position: Vec3.scale(Vec3(), camera.state.position, 4) }, 0);
    const distance = Vec3.distance(camera.state.position, camera.state.target);
    camera.setFixedClip({ near: distance, far: distance + 10 });
    images.push(await readCanvas(plugin));
    camera.setFixedClip(undefined);
  }
  const { width, height } = CanvasSize;
  let [most, brightest] = [0, 0];
  for (let y = 0; y < height; ++y) {
    for (let x = 0; x < width; ++x) {
      if (Math.hypot(x - width / 2, y - height / 2) > width / 24) continue;
      const i = (y * width + x) * 4;
      most = Math.max(most, Math.abs(images[0][i] - images[1][i]));
      brightest = Math.max(brightest, images[0][i]);
    }
  }
  expect(brightest).toBeGreaterThan(60);
  // the same; 7 on WebGL and 8 on WebGPU where the cap mirrors as rough as the normals behind it change
  expect(most).toBeLessThan(3);
}

/** The ball looks as the light of the room has it */
export async function expectLitByRoom(plugin: HeadlessPluginContext, view: RoomView) {
  // Node has no images to show a skybox with, said so; its light is read from the files
  if (view.room === 'skybox') vi.spyOn(console, 'error').mockImplementation(() => {});
  const { off, offEven, linear } = await getOffRoom(plugin, view);
  expect(linear).toBe(view.colorSpace === 'linear');
  expect(off.length).toBeGreaterThan(500);
  // of 255, on both backends: 0.4 to 1.3 for matte balls (what nine numbers a color leave out), 0.3 to 0.6 for metal (the
  // edges of what it mirrors); in an even light 7.4 to 13.3 and 4.9 to 12.0
  expect(getMean(off)).toBeLessThan(2.2);
  expect(getMean(offEven)).toBeGreaterThan(4);
}

/** A panorama shown has its colors in the directions that its light comes from, turned with it, in either color space */
export async function expectPanoramaShown(plugin: HeadlessPluginContext) {
  const getLight = (x: number, y: number, z: number) => [0.5 + 0.4 * x, 0.5 + 0.4 * y, 0.5 + 0.4 * z] as const;
  const params = createFile('colors.hdr', createHdrPanorama(256, getLight));
  await showInStudio(plugin, [Ball], {});
  const canvas = plugin.canvas3d!;
  // (small, much of what is around in view)
  const { position, target } = canvas.camera.state;
  canvas.camera.setState({ position: Vec3.scaleAndAdd(Vec3(), target, Vec3.sub(Vec3(), position, target), 3) }, 0);
  const { graphics, camera } = canvas;
  for (const colorSpace of ['display', 'linear'] as const) {
    canvas.setProps({
      camera: { ...canvas.props.camera, fov: 90 },
      renderer: { ...canvas.props.renderer, colorSpace, environment: { name: 'off', params: {} } },
      postprocessing: {
        ...canvas.props.postprocessing,
        enabled: true,
        background: {
          variant: {
            name: 'panorama',
            params: {
              source: { name: 'file', params },
              rotation: { x: 0, y: 90, z: 0 },
              blur: 0,
              opacity: 1,
              saturation: 0,
              lightness: 0,
            },
          },
        },
      },
    });
    await graphics.resources.pending.whenReady();
    const pixels = await readCanvas(plugin);
    const { width, height } = CanvasSize;
    const rays = createAtomRays(camera, [Ball]);
    const { projection } = camera;
    const toWorld = Mat4.invert(Mat4(), camera.view);
    const off: number[] = [];
    const offUnturned: number[] = [];
    for (let y = 1; y < height; y += 5) {
      for (let x = 1; x < width; x += 5) {
        // (nor the edge of the ball)
        if (rays.getPoint(x, y) || rays.getPoint(x - 2, y - 2) || rays.getPoint(x + 2, y + 2)) continue;
        const d = Vec3.create(
          (((x + 0.5) / width) * 2 - 1) / projection[0],
          (1 - ((y + 0.5) / height) * 2) / projection[5],
          -1,
        );
        Vec3.normalize(d, Vec3.transformDirection(d, d, toWorld));
        const i = (y * width + x) * 4;
        const getOff = (at: Vec3) =>
          getLight(at[0], at[1], at[2]).map((v, c) => Math.abs(encode(v) * 255 - pixels[i + c]));
        off.push(...getOff(Turned(d)));
        offUnturned.push(...getOff(d));
      }
    }
    expect(off.length).toBeGreaterThan(1000);
    // of 255, on both backends: 0.3 and 0.4; 43 where it is not turned
    expect(getMean(off)).toBeLessThan(1.5);
    expect(getMean(offUnturned)).toBeGreaterThan(20);
  }
}

/** The light that atoms reflect onto each other outdoors has the color of the light there */
export async function expectReflectedOutdoors(plugin: HeadlessPluginContext) {
  await plugin.clear();
  const room = 'sky';
  // (no surface lit up to white)
  const ambientIntensity = 0.7;
  const pixels = await traceAtoms(plugin, Bowl, {
    rays: 64,
    steps: 24,
    refineSteps: 0,
    closer: true,
    lights: [],
    ambientIntensity,
    colorSpace: 'linear',
    environment: { name: room, params: DefaultRoomParams },
  });
  if (!pixels) return false;
  const { camera, props } = plugin.canvas3d!;
  expect(props.renderer.colorSpace).toBe('linear');
  const { ambient } = getLightIntensities(ambientIntensity, [], 'linear');
  const { from } = createRoom(EnvironmentSources[room]);
  const rays = createAtomRays(camera, Bowl);
  const colors = Bowl.map((a) => Color.toVec3Linear(Vec3(), a.color));
  const noLights = { count: 0, direction: [], color: [], ambient: Vec3.create(1, 1, 1) };
  // how much more blue than red
  const tint: number[] = [];
  const tintOff: number[] = [];
  pixels.forEach((list, atom) => {
    for (let i = 0; i < list.length; i += 20) {
      const { x, y, reflected } = list[i];
      const point = rays.getPoint(x, y);
      if (point?.atom !== atom) continue;
      const cast = castReflected(rays, point, colors, noLights, props.illumination.bounces, 512, from);
      tint.push((cast[2] - cast[0]) * 255);
      tintOff.push(((reflected[2] - reflected[0]) / ambient) * 255 - (cast[2] - cast[0]) * 255);
    }
  });
  expect(tint.length).toBeGreaterThan(300);
  // 35 of 255 on WebGPU, 34 on WebGL, and 1.5 and 0.8 off; 9.7 where bounces get the same light from everywhere
  expect(getMean(tint)).toBeGreaterThan(8);
  expect(Math.abs(getMean(tintOff))).toBeLessThan(3);
  return true;
}
