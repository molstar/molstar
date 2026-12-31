/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { expect, vi } from 'vitest';
import { arraySum } from '@molstar/core/util/array';
import { now } from '@molstar/core/util/now';
import { Color } from '@molstar/core/util/color';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { DefaultCanvas3DParams } from '@molstar/graphics/canvas3d/canvas3d';
import type { TracingPass } from '@molstar/graphics/canvas3d/passes/tracing';
import type { IlluminationProps } from '@molstar/graphics/canvas3d/passes/params';
import { TraceQuality } from '@molstar/graphics/canvas3d/passes/trace-quality';
import type { TextureData } from '@molstar/graphics/gl/context';
import { getDisplayLight, type RendererProps } from '@molstar/graphics/gl/renderer';
import type { SpacefillParams } from '@molstar/graphics/repr/structure/representation/spacefill';
import type { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { castLightShare, castReflected, castShareOf, castSkyShare, createAtomRays } from './exact-light.js';

// What illumination's rays gather and what the denoise leaves of their noise: the shaders are written twice (GLSL,
// WGSL), each backend's tests hold the same of theirs (`webgl-illumination`, `webgpu-illumination`).

/** An atom of one color */
export interface Atom {
  readonly position: readonly [number, number, number];
  readonly color: Color;
  /** how much light it gives off, of its own color; none by default */
  readonly emissive?: number;
}

/** A pixel's light, from 0 to 1 */
export interface TracedPixel {
  /** in the view, from its top left */
  readonly x: number;
  readonly y: number;
  /** what its surface is lit with, nothing hiding a light from it */
  readonly shaded: Vec3;
  /** its color in the image: what its rays light it with, on average */
  readonly shown: Vec3;
  /** of that, what other surfaces reflect onto it, before its own color */
  readonly reflected: Vec3;
  /** the share of its shading that is left: of its rays, those that leave the scene; of the lights', those in sight */
  readonly open: number;
}

/** The pass that traces `plugin`'s canvas (private to the illumination pass), undefined where it cannot trace */
export function getTracingPass(plugin: HeadlessPluginContext) {
  const { illumination } = plugin.renderer.canvas3dContext!.passes;
  if (!illumination?.supported) return;
  return (illumination as unknown as { tracing: TracingPass }).tracing;
}

/** A view's rectangle in shares of the canvas, from its top left */
export interface ViewShare {
  readonly x: number;
  readonly y: number;
  readonly width: number;
  readonly height: number;
}

/** A view of part of the canvas, off its center both ways and of another shape */
export const PartOfCanvas: ViewShare = { x: 0.25, y: 0, width: 0.75, height: 0.5 };

/** How atoms are drawn, besides illumination */
export interface AtomDrawing {
  /** in part of the canvas */
  readonly view?: ViewShare;
  /** by these, not by the default light */
  readonly lights?: RendererProps['light'];
  /** the ambient light's, not the default one */
  readonly ambientIntensity?: number;
  /** 1 by default */
  readonly exposure?: number;
  /** display values by default */
  readonly colorSpace?: RendererProps['colorSpace'];
  /** none by default */
  readonly environment?: RendererProps['environment'];
  /** the representation's params: `Unlit`, `Coarse` */
  readonly typeParams?: Partial<PD.Values<SpacefillParams>>;
}

/** In their colors, not lit */
export const Unlit: AtomDrawing['typeParams'] = { ignoreLight: true };

/** As meshes of 20 triangles, with the normals of a sphere */
export const Coarse: AtomDrawing['typeParams'] = { tryUseImpostor: false, quality: 'custom', detail: 0 };

/** `atoms` as spacefill on `plugin`'s canvas, the first there */
export async function addAtoms(
  plugin: HeadlessPluginContext,
  atoms: readonly Atom[],
  typeParams: AtomDrawing['typeParams'] = {},
) {
  await plugin.init();
  const [dark, emitters] = [atoms.filter((a) => !a.emissive), atoms.filter((a) => a.emissive)];
  if (dark.length) await addMoreAtoms(plugin, dark, typeParams);
  for (const atom of emitters) await addMoreAtoms(plugin, [atom], { ...typeParams, emissive: atom.emissive });
}

/** `atoms` as spacefill, a structure of their own */
export async function addMoreAtoms(
  plugin: HeadlessPluginContext,
  atoms: readonly Atom[],
  typeParams: AtomDrawing['typeParams'],
) {
  const f = (v: number) => v.toFixed(3).padStart(8);
  const pdb = atoms.map(({ position: [x, y, z] }, i) => {
    // a chain each: the color theme's
    const chain = String.fromCharCode(65 + i);
    return `ATOM  ${String(i + 1).padStart(5)}  CA  ALA ${chain}   1    ${f(x)}${f(y)}${f(z)}  1.00  0.00           C`;
  });
  const data = await plugin.builders.data.rawData({ data: `${pdb.join('\n')}\nEND\n`, label: 'atoms' });
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
  const model = await plugin.builders.structure.createModel(trajectory);
  const structure = await plugin.builders.structure.createStructure(model);
  const colors = atoms.map((a) => a.color);
  await plugin.builders.structure.representation.addRepresentation(structure, {
    type: 'spacefill',
    typeParams,
    color: 'chain-id',
    colorParams: { palette: { name: 'colors', params: { list: { kind: 'set', colors } } } },
  });
}

/** `atoms` as spacefill, in reach of `plugin`'s canvas, illuminated with `props` over the defaults */
export async function showAtoms(
  plugin: HeadlessPluginContext,
  atoms: readonly Atom[],
  props: Partial<IlluminationProps>,
  { view, lights, ambientIntensity, exposure, colorSpace, environment, typeParams }: AtomDrawing = {},
) {
  await addAtoms(plugin, atoms, typeParams);
  const canvas = plugin.canvas3d!;
  // (of what these change, nothing that a test before left: several may share a plugin)
  const { cameraFog, renderer, illumination, userInteractionReleaseMs } = DefaultCanvas3DParams;
  canvas.setProps({
    userInteractionReleaseMs,
    viewport: view ? { name: 'relative-frame', params: view } : { name: 'canvas', params: {} },
    camera: { ...canvas.props.camera, mode: 'perspective' },
    cameraFog,
    multiSample: { ...canvas.props.multiSample, mode: 'off' },
    // (its glow lies over what gives off light)
    postprocessing: { ...canvas.props.postprocessing, bloom: { name: 'off', params: {} } },
    // no atom's color: a pixel is told by its color
    renderer: {
      ...canvas.props.renderer,
      light: lights ?? renderer.light,
      ambientIntensity: ambientIntensity ?? renderer.ambientIntensity,
      exposure: exposure ?? renderer.exposure,
      colorSpace: colorSpace ?? renderer.colorSpace,
      environment: environment ?? renderer.environment,
      backgroundColor: Background,
    },
    illumination: { ...illumination, enabled: true, ...props },
  });
  canvas.handleResize();
  canvas.requestCameraReset({ durationMs: 0 });
}

const Background = Color(0x0000ff);

/**
 * Ticks of `plugin`'s canvas, a second apart: `frame` draws its next iteration, the first of an image where `anew`;
 * `warmUp` frames until they start nothing that has them drawn again once it is done: what they draw with compiles, the
 * second of a view reads back what it drew
 */
export function createTicks(plugin: HeadlessPluginContext) {
  const canvas = plugin.canvas3d!;
  let time: number = now();
  const tick = () => canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
  const frame = async (anew = false) => {
    if (anew) canvas.requestDraw();
    tick();
    await canvas.graphics.resources.pending.whenReady();
  };
  const warmUp = async () => {
    const { pending } = canvas.graphics.resources;
    for (let quiet = 0; quiet < 2; ) {
      await pending.whenReady();
      canvas.requestDraw();
      tick();
      quiet = pending.isReady() ? quiet + 1 : 0;
    }
  };
  return { tick, frame, warmUp };
}

/** A ray a pixel an iteration, however long that takes */
const Quality: Partial<IlluminationProps> = { rendersPerFrame: [1, 1], steps: 24, refineSteps: 1, targetFps: 0 };

/**
 * The light of each of `atoms` by its pixels, after `rays` rays a pixel; undefined where the backend cannot trace.
 * `closer`: from close by, at half the distance or at this share of it (`comeCloser`)
 */
export async function traceAtoms(
  plugin: HeadlessPluginContext,
  atoms: readonly Atom[],
  options: Partial<IlluminationProps> & AtomDrawing & { rays: number; closer?: true | number },
): Promise<TracedPixel[][] | undefined> {
  const { rays, closer, view, lights, ambientIntensity, exposure, colorSpace, environment, typeParams, ...props } =
    options;
  const drawing = { view, lights, ambientIntensity, exposure, colorSpace, environment, typeParams };
  const maxIterations = Math.ceil(Math.log2(rays));
  await showAtoms(plugin, atoms, { ...Quality, maxIterations, denoise: false, ...props }, drawing);
  if (closer) comeCloser(plugin, closer === true ? undefined : closer);
  const { graphics, camera, setProps } = plugin.canvas3d!;
  setProps({ cameraFog: { name: 'off', params: {} } });
  const { frame, warmUp } = createTicks(plugin);
  await warmUp();
  const tracing = getTracingPass(plugin);
  if (!tracing) return;
  await frame(true);
  for (let i = 1; i < rays; ++i) await frame();

  const color = await graphics.readTextureData(tracing.colorTextureOpaque);
  const shaded = await graphics.readTextureData(tracing.shadedTextureOpaque);
  const light = await graphics.readTextureData(tracing.accumulateTarget.texture);
  const image = await graphics.readTextureData(tracing.composeTarget.texture);
  const toVec3 = colorSpace === 'linear' ? Color.toVec3Linear : Color.toVec3Normalized;
  const colors = atoms.map((a) => toVec3(Vec3(), a.color));
  const pixels = atoms.map((): TracedPixel[] => []);
  const { viewport } = camera;
  for (let i = 0; i < color.width * color.height; ++i) {
    // past the view what was drawn there before; the rows go from the bottom on WebGL
    const row = Math.floor(i / color.width);
    const x = (i % color.width) - viewport.x;
    const y = (graphics.capabilities.backend === 'webgpu' ? row : color.height - 1 - row) - viewport.y;
    if (x < 0 || y < 0 || x >= viewport.width || y >= viewport.height) continue;
    const c = texel(color, i);
    const atom = colors.findIndex((a) => Vec3.distance(a, c) < 0.01);
    if (atom < 0) continue;
    pixels[atom].push({
      x,
      y,
      shaded: texel(shaded, i),
      shown: texel(image, i),
      reflected: texel(light, i),
      open: light.array[i * 4 + 3],
    });
  }
  return pixels;
}

/** the texel `i` of `data`, from 0 to 1 */
function texel({ array }: TextureData, i: number) {
  const scale = array instanceof Uint8Array ? 1 / 255 : 1;
  return Vec3.create(array[i * 4] * scale, array[i * 4 + 1] * scale, array[i * 4 + 2] * scale);
}

/** A lone atom hides no light from itself: its rays all leave, each pixel's gathers what it is lit with */
export function expectUnoccluded(pixels: readonly TracedPixel[]) {
  expect(pixels.length).toBeGreaterThan(50);
  const darker = getMostOver(pixels, 'shaded', 'shown');
  // 0 on WebGPU, half of one on WebGL (rounding); 5 and 13 of 255 without the depths taken along the surface
  expect(darker).toBeLessThan(1 / 255);
}

/** Nor does one drawn as a coarse mesh, but for a few pixels of its outline, where the depths around tell no facet */
export function expectFacetsUnoccluded(pixels: readonly TracedPixel[]) {
  expect(pixels.length).toBeGreaterThan(500);
  const darker = pixels.filter((p) => p.open < 0.98).length / pixels.length;
  // 0.008 on both backends; 0.25 with rays that leave the smooth surface of the normals, not the facet
  expect(darker).toBeLessThan(0.02);
}

/** Atoms in pairs, the left one of each a little nearer to the viewer: it just keeps `LevelLights`' left one off the other */
const Ridge: readonly Atom[] = [-3.5, 0, 3.5].flatMap((y, i): Atom[] => [
  { position: [-3.2, y, 0.4], color: Color(0x802010 + i * 0x001010) },
  { position: [0, y, 0], color: Color(0x208010 + i * 0x100010) },
]);

/** The light from the left on `Ridge`, as coarse meshes, for `expectHiddenByRidge` */
export function traceRidge(plugin: HeadlessPluginContext) {
  const lighting = {
    lights: [LevelLights![0]],
    ambientIntensity: 0,
    shadowEnable: true,
    shadowSoftness: 0.01,
    bounces: 1,
  };
  return traceAtoms(plugin, Ridge, { rays: 64, closer: true, ...lighting, typeParams: Coarse });
}

/**
 * An atom as a coarse mesh lies in another's shadow wherever a sphere would, also where its facets turn away from the
 * light: a shadow's edge does not follow them. `pixels`: of `plugin`'s canvas, by `traceRidge`
 */
export function expectHiddenByRidge(plugin: HeadlessPluginContext, pixels: readonly (readonly TracedPixel[])[]) {
  const { camera, props } = plugin.canvas3d!;
  const rays = createAtomRays(camera, Ridge);
  const toLight = Vec3.create(-1, 0, 0);
  const open = pixels.flatMap((list, atom) =>
    list.flatMap((p) => {
      const point = rays.getPoint(p.x, p.y);
      if (point?.atom !== atom || Vec3.dot(point.normal, toLight) < 0.05) return [];
      return castLightShare(rays, point, toLight, 2 * props.illumination.shadowSoftness) === 0 ? [p.open] : [];
    }),
  );
  expect(open.length).toBeGreaterThan(400);
  // 0.003 on WebGPU, 0.005 on WebGL; 0.08 on both with rays to the light that are lifted off the facet they leave
  expect(arraySum(open) / open.length).toBeLessThan(0.02);
}

/** Three bonded atoms side by side, the lines they meet in slanted across the pixels, for `expectLitContact` */
export const Bonded: readonly Atom[] = [
  { position: [-2.5, -0.8, 0], color: Color(0x804020) },
  { position: [0, 0.8, 0], color: Color(0x208040) },
  { position: [2.5, -0.8, 0], color: Color(0x402080) },
];

/**
 * Where two atoms meet, as much light arrives as rays cast at the atoms themselves find: no dark line along the contact.
 * `pixels`: of `plugin`'s canvas, that shows `atoms`
 */
export function expectLitContact(
  plugin: HeadlessPluginContext,
  atoms: readonly Atom[],
  pixels: readonly (readonly TracedPixel[])[],
) {
  const rays = createAtomRays(plugin.canvas3d!.camera, atoms);
  const at = new Map(pixels.flatMap((list, atom) => list.map((p) => [`${p.x} ${p.y}`, atom])));
  const off: number[] = [];
  pixels.forEach((list, atom) => {
    for (const p of list) {
      // beside a pixel of the other atom
      const beside = [`${p.x - 1} ${p.y}`, `${p.x + 1} ${p.y}`, `${p.x} ${p.y - 1}`, `${p.x} ${p.y + 1}`];
      if (!beside.some((k) => at.has(k) && at.get(k) !== atom)) continue;
      const point = rays.getPoint(p.x, p.y);
      // (at an atom's outline the rays may just miss it)
      if (point?.atom === atom) off.push(p.open - castSkyShare(rays, point));
    }
  });
  expect(off.length).toBeGreaterThan(50);
  // 0.007 on both backends; -0.012 with the other atom's depths taken along the plane of the ray's own
  expect(arraySum(off) / off.length).toBeGreaterThan(-0.003);
  // -0.03; -0.09 so
  expect(Math.min(...off)).toBeGreaterThan(-0.06);
}

/** Atoms in a row, those on the sides nearer to the viewer: they keep `SideLights` off the one between */
export const Valley: readonly Atom[] = [
  { position: [-4, 0, 2], color: Color(0x804020) },
  { position: [0, 0, 0], color: Color(0x208040) },
  { position: [4, 0, 1], color: Color(0x402080) },
];

/** The same in light colors */
export const LightValley: readonly Atom[] = Valley.map(({ position }, i) => {
  return { position, color: Color([0xd0a080, 0x80d0a0, 0xa080d0][i]) };
});

/** Three white lights, each by itself as bright as a surface is shown at most */
export const StrongLights: RendererProps['light'] = [
  { inclination: 110, azimuth: 160, color: Color(0xffffff), intensity: 1 },
  { inclination: 115, azimuth: 10, color: Color(0xffffff), intensity: 1 },
  { inclination: 150, azimuth: 90, color: Color(0xffffff), intensity: 1 },
];

/** A white and a red light, low from either side */
export const SideLights: RendererProps['light'] = [
  { inclination: 110, azimuth: 160, color: Color(0xffffff), intensity: 0.6 },
  { inclination: 115, azimuth: 10, color: Color(0xff0000), intensity: 0.5 },
];

/**
 * A surface is lit by what reaches it: by each light where it is in sight, whatever covers the sky there, by the ambient
 * light by the sky it sees. As rays cast at the atoms themselves find, in every color, and no brighter than a surface is
 * shown: `StrongLights` hide each other's shadows. `pixels`: of `plugin`'s canvas, that shows `atoms`, with
 * `shadowEnable` and no light from other surfaces (`bounces` 1)
 */
export function expectLitByEachLight(
  plugin: HeadlessPluginContext,
  atoms: readonly Atom[],
  pixels: readonly (readonly TracedPixel[])[],
) {
  const { camera, props } = plugin.canvas3d!;
  const { light, ambientColor, ambientIntensity } = props.renderer;
  const { count, direction, color, ambient } = getDisplayLight(light, ambientColor, ambientIntensity);
  const rays = createAtomRays(camera, atoms);
  const colors = atoms.map((a) => Color.toVec3Normalized(Vec3(), a.color));
  const toLight = Vec3();
  const off: number[] = [];
  let shadowed = 0;
  pixels.forEach((list, atom) => {
    for (const p of list) {
      const point = rays.getPoint(p.x, p.y);
      if (point?.atom !== atom) continue;
      const sky = castSkyShare(rays, point, 256);
      const all = Vec3.clone(ambient);
      const left = Vec3.scale(Vec3(), ambient, sky);
      for (let i = 0; i < count; ++i) {
        Vec3.negate(toLight, Vec3.fromArray(toLight, direction, i * 3));
        const facing = Vec3.dot(point.normal, toLight);
        if (facing <= 0) continue;
        const share = castLightShare(rays, point, toLight, props.illumination.shadowSoftness);
        if (share < 0.5) shadowed += 1;
        for (let c = 0; c < 3; ++c) {
          all[c] += facing * color[i * 3 + c];
          left[c] += share * facing * color[i * 3 + c];
        }
      }
      const shown = (light: Vec3, c: number) => Math.min(colors[atom][c] * light[c], 0.99);
      for (let c = 0; c < 3; ++c) off.push(p.shown[c] - (p.shaded[c] * shown(left, c)) / shown(all, c));
    }
  });
  expect(shadowed).toBeGreaterThan(50);
  // 0.6 of 255 on both backends, 2.1 where a covered sky takes from the lights too, 1.7 where only the first pixels of
  // a ray are looked at; in part of a canvas, of pixels twice as large, 1.0 and 1.2, 3.8 without `getTargetProjection`
  const inPart = props.viewport.name !== 'canvas';
  // by strong lights 4.2 on both (what each ray finds is cut off, not what all do), 15 where their shadows are taken off
  // what is shown
  const strong = props.renderer.light === StrongLights;
  expect(Math.sqrt(arraySum(off.map((v) => v * v)) / off.length)).toBeLessThan((strong ? 6 : inPart ? 1.8 : 1.2) / 255);
  // 0.0, in part of a canvas 0.1; 0.5 to 0.7 with any of these; by strong lights 0.7 on WebGPU, 0.9 on WebGL, 5 so
  expect(Math.abs(arraySum(off) / off.length)).toBeLessThan((strong ? 2 : 0.3) / 255);
}

/** Atoms well apart in a square, each of a color: their rays cross the background to the next ones */
const Scattered: readonly Atom[] = Array.from({ length: 25 }, (_, i) => {
  return { position: [((i % 5) - 2) * 9, (Math.floor(i / 5) - 2) * 9, 0], color: Color(0xf0f0f0 - i * 0x050000) };
});

/** The light of atoms well apart, for `expectLitScattered` */
export function traceScattered(plugin: HeadlessPluginContext) {
  return traceAtoms(plugin, Scattered, { rays: 64, closer: true, shadowEnable: false });
}

/**
 * Atoms well apart hide the sky from each other, and light each other, as rays cast at the atoms themselves find: a ray
 * that hits one beside its outline does not leave the scene. `pixels`: of `plugin`'s canvas, by `traceScattered`
 */
export function expectLitScattered(plugin: HeadlessPluginContext, pixels: readonly (readonly TracedPixel[])[]) {
  const rays = createAtomRays(plugin.canvas3d!.camera, Scattered);
  const off = pixels.flatMap((list, atom) =>
    list.flatMap((p) => {
      const point = rays.getPoint(p.x, p.y);
      return point?.atom === atom ? [p.open - castSkyShare(rays, point, 256)] : [];
    }),
  );
  expect(off.length).toBeGreaterThan(1000);
  // 0.050 on both backends; 0.087 with those hits thrown away, 0.067 with only those kept that were found beside it while
  // searching closer
  expect(arraySum(off) / off.length).toBeLessThan(0.06);
  const over = getReflectedOver(plugin, Scattered, pixels).flat();
  // -7 of 255 on WebGPU, -6 on WebGL; -12 with the hits thrown away, -9 with some
  expect(arraySum(over) / over.length).toBeGreaterThan(-8 / 255);
}

/** Atoms in a row, well apart: those on the sides keep `LevelLights` off the one between */
const Apart: readonly Atom[] = [
  { position: [-14, 0, 0], color: Color(0x804020) },
  { position: [0, 0, 0], color: Color(0x208040) },
  { position: [14, 0, 0], color: Color(0x402080) },
];

/** A light from the left and one from the right */
const LevelLights: RendererProps['light'] = [
  { inclination: 90, azimuth: 0, color: Color(0xffffff), intensity: 0.6 },
  { inclination: 90, azimuth: 180, color: Color(0xffffff), intensity: 0.6 },
];

/** The light of atoms far apart, by rays of `steps` steps, for `expectHiddenFromLights` */
export function traceApart(plugin: HeadlessPluginContext, steps: number) {
  const lighting = { lights: LevelLights, ambientIntensity: 0, shadowEnable: true, shadowSoftness: 0.01, bounces: 1 };
  return traceAtoms(plugin, Apart, { rays: 64, steps, ...lighting });
}

/**
 * What hides a light from a pixel, far from it, is found by all of its rays of 9 steps, by some of those of 2: where all
 * took the same two, all would miss it. `pixels`: of `plugin`'s canvas, by `traceApart`
 */
export function expectHiddenFromLights(
  plugin: HeadlessPluginContext,
  [, pixels]: readonly (readonly TracedPixel[])[],
  steps: number,
) {
  const { camera, props } = plugin.canvas3d!;
  const rays = createAtomRays(camera, Apart);
  const open = pixels.flatMap((p) => {
    const point = rays.getPoint(p.x, p.y);
    if (point?.atom !== 1) return [];
    // (one of the two lights shines on it)
    const toLight = Vec3.create(Math.sign(point.normal[0]), 0, 0);
    if (Vec3.dot(point.normal, toLight) < 0.1) return [];
    if (castLightShare(rays, point, toLight, props.illumination.shadowSoftness) > 0) return [];
    // (one that passes less than a pixel below the top of the next atom may miss what the depth shows of it)
    return rays.getNext(point, toLight)!.normal[2] < 0.75 ? [p.open] : [];
  });
  expect(open.length).toBeGreaterThan(10);
  // 0 on both backends, 0.7 where only the first pixels of a ray are looked at; of 2 steps 0.75 on WebGPU, 0.70 on WebGL,
  // 1 with the same ones for all
  expect(Math.max(...open)).toBeLessThan(steps > 2 ? 0.1 : 0.9);
}

/** A black, a white and a red atom side by side, for `expectReceiverColored` */
export const BlackWhiteRed: readonly Atom[] = [
  { position: [-1.7, 0, 0], color: Color(0x000000) },
  { position: [1.7, 0, 0], color: Color(0xf0f0f0) },
  { position: [0, -2.6, 0.6], color: Color(0xe02010) },
];

/**
 * The light an atom reflects on others has its color, once, and takes on theirs: the red one's shows on the white one,
 * the black one is no brighter anywhere than it is lit
 */
export function expectReceiverColored([black, white]: readonly (readonly TracedPixel[])[]) {
  expect(black.length).toBeGreaterThan(50);
  expect(white.length).toBeGreaterThan(50);
  const brighter = getMostOver(black, 'shown', 'shaded');
  // 0; 29 of 255 on both backends without its own color
  expect(brighter).toBeLessThan(1 / 255);
  const redder = Math.max(...white.map((p) => p.shown[0] - p.shown[1]));
  // 17 of 255 on WebGPU, 12 on WebGL; 0 without reflected light
  expect(redder).toBeGreaterThan(5 / 255);
  const [r, g, b] = [0, 1, 2].map((c) => arraySum(white.map((p) => p.reflected[c])));
  // 0.08 on both backends, as in the red atom's color (gray light aside); 0.02 and 0.03 with that color twice
  expect((g - b) / (r - g)).toBeGreaterThan(0.05);
}

/** An atom that gives off light, in the cup of others that do not: they cover much of its sky */
const Emitter: readonly Atom[] = [
  { position: [0, 0, 0], color: Color(0x603018), emissive: 0.5 },
  { position: [-4.5, 0, 2], color: Color(0x406080) },
  { position: [4.5, 0, 2], color: Color(0x506080) },
  { position: [0, -4.5, 2], color: Color(0x407080) },
  { position: [0, 4.5, 2], color: Color(0x406090) },
];

/** The light of an atom that gives off some, at another exposure than 1, for `expectEmittedOnce`; no light but the sky's */
export function traceEmitter(plugin: HeadlessPluginContext) {
  const lighting = { exposure: 1.4, shadowEnable: false, bounces: 1, typeParams: Unlit };
  return traceAtoms(plugin, Emitter, { rays: 64, closer: true, ...lighting });
}

/**
 * What an atom gives off is on it once, as without illumination, and what covers it takes none of that: it is as bright
 * as its light that is left and its emission are together, besides what the others reflect. They get twice as much off
 * it as rays cast at it find (`trace`). `pixels`: of `plugin`'s canvas, by `traceEmitter`
 */
export function expectEmittedOnce(plugin: HeadlessPluginContext, pixels: readonly (readonly TracedPixel[])[]) {
  const { camera, props } = plugin.canvas3d!;
  const { exposure } = props.renderer;
  const rays = createAtomRays(camera, Emitter);
  const [{ color, emissive }] = Emitter;
  const own = Color.toVec3Normalized(Vec3(), color);
  const over: number[] = [];
  const onOthers = { cast: 0, traced: 0 };
  pixels.forEach((list, atom) => {
    for (const p of list) {
      const point = rays.getPoint(p.x, p.y);
      if (point?.atom !== atom) continue;
      if (atom === 0) {
        over.push(p.shown[0] - own[0] * (exposure * (p.open + emissive!) + p.reflected[0]));
      } else {
        onOthers.cast += own[0] * exposure * emissive! * castShareOf(rays, point, 0);
        onOthers.traced += p.reflected[0];
      }
    }
  });
  expect(over.length).toBeGreaterThan(80);
  // 0.2 of 255 on WebGPU, 0.1 on WebGL; 29 where the compose adds all of the emission to the shading that has it, -20
  // where it adds none, -6 where it adds what is missing as at an exposure of 1
  expect(Math.abs(arraySum(over) / over.length)).toBeLessThan(1.5 / 255);
  // 1.82 on WebGPU, 1.83 on WebGL (some rays miss the part of it that is hidden from the eye); 0.91 of what it shows
  // itself, 1.30 as at an exposure of 1
  expect(onOthers.traced / onOthers.cast).toBeGreaterThan(1.55);
  expect(onOthers.traced / onOthers.cast).toBeLessThan(2.1);
}

/** A white atom that gives off as much light as it is lit with, in linear light, for `expectOverWhite` */
export function traceOverWhite(plugin: HeadlessPluginContext) {
  const atom = { position: [0, 0, 0], color: Color(0xffffff), emissive: 1 } as const;
  return traceAtoms(plugin, [atom], { rays: 4, shadowEnable: false, colorSpace: 'linear', typeParams: Unlit });
}

/** In linear light an atom is as bright as its light and its emission are together: white is no bound */
export function expectOverWhite([pixels]: readonly (readonly TracedPixel[])[]) {
  expect(pixels.length).toBeGreaterThan(50);
  // 2 on both backends; 1 where the shaded input is at most 1 with its emission
  expect(Math.min(...pixels.map((p) => p.shown[0]))).toBeGreaterThan(1.98);
  expect(Math.max(...pixels.map((p) => p.shown[0]))).toBeLessThan(2.02);
}

/** A bowl of atoms in light colors, open to the viewer: much of their light they get off each other */
export const Bowl: readonly Atom[] = Array.from({ length: 25 }, (_, i) => {
  const x = (i % 5) - 2;
  const y = Math.floor(i / 5) - 2;
  const z = Math.max(Math.abs(x), Math.abs(y));
  return { position: [x * 5.5, y * 5.5, z * 4], color: Color(0xf0f0f0 - i * 0x050000) };
});

/** An atom in view between two that are nearer to the viewer: they turn their backs to it */
const Between: readonly Atom[] = [
  { position: [0, 0, 0], color: Color(0xf0f0f0) },
  { position: [-5, 0, 7], color: Color(0xe8f0f0) },
  { position: [5, 0, 7], color: Color(0xe0f0f0) },
];

/** A layer of atoms and four in front of it, whose sides away from the viewer are dark: a packed structure's */
const Layers: readonly Atom[] = [
  ...Array.from({ length: 16 }, (_, i) => [((i % 4) - 1.5) * 4.8, (Math.floor(i / 4) - 1.5) * 4.8, 0] as const),
  ...Array.from({ length: 4 }, (_, i) => [((i % 2) - 0.5) * 8, (Math.floor(i / 2) - 0.5) * 8, 5.5] as const),
].map((position, i) => ({ position, color: Color(0xf0f0f0 - i * 0x040000) }));

/** A light from the viewer: it reaches no surface's back */
const FrontLight: RendererProps['light'] = [{ inclination: 180, azimuth: 0, color: Color(0xffffff), intensity: 1 }];

/** The light in a bowl of atoms, for `expectReflected`: by few looks at a ray, and none closer at where it hits */
export function traceBowl(plugin: HeadlessPluginContext) {
  const quality = { rays: 64, steps: 9, refineSteps: 0 };
  return traceAtoms(plugin, Bowl, { ...quality, closer: true, lights: SideLights, shadowEnable: true });
}

/** The ambient light alone between two layers of atoms, for `expectDarkSides` */
export function traceLayers(plugin: HeadlessPluginContext) {
  return traceAtoms(plugin, Layers, { rays: 64, closer: 0.25, lights: [], ambientIntensity: 1, shadowEnable: false });
}

/** The light of an atom between the backs of two others, for `expectDarkBacks` */
export function traceBetween(plugin: HeadlessPluginContext) {
  const lighting = { lights: FrontLight, ambientIntensity: 0, shadowEnable: true };
  return traceAtoms(plugin, Between, { rays: 64, closer: true, ...lighting });
}

/**
 * How much more light the others reflect onto each of `atoms` than paths cast at the atoms themselves bring, by its
 * pixels (some of them: each takes its paths). `pixels`: of `plugin`'s canvas, that shows them
 */
function getReflectedOver(
  plugin: HeadlessPluginContext,
  atoms: readonly Atom[],
  pixels: readonly (readonly TracedPixel[])[],
) {
  const { camera, props } = plugin.canvas3d!;
  const { light, ambientColor, ambientIntensity } = props.renderer;
  const lights = getDisplayLight(light, ambientColor, ambientIntensity);
  const rays = createAtomRays(camera, atoms);
  const colors = atoms.map((a) => Color.toVec3Normalized(Vec3(), a.color));
  return pixels.map((list, atom) => {
    const over: number[] = [];
    for (let i = 0; i < list.length; i += 5) {
      const point = rays.getPoint(list[i].x, list[i].y);
      if (point?.atom !== atom) continue;
      const cast = castReflected(rays, point, colors, lights, props.illumination.bounces);
      over.push(list[i].reflected[1] - cast[1]);
    }
    return over;
  });
}

/** Atoms get as much light off each other as paths cast at them bring. `pixels`: by `traceBowl` */
export function expectReflected(plugin: HeadlessPluginContext, pixels: readonly (readonly TracedPixel[])[]) {
  const over = getReflectedOver(plugin, Bowl, pixels).flat();
  expect(over.length).toBeGreaterThan(100);
  // 0.7 of 255 on both backends; 2.6 where only the first pixels of a bounced ray are looked at
  expect(Math.abs(arraySum(over) / over.length)).toBeLessThan(1.5 / 255);
}

/** None comes off the back of an atom that its front reflects. `pixels`: by `traceBetween` */
export function expectDarkBacks(plugin: HeadlessPluginContext, pixels: readonly (readonly TracedPixel[])[]) {
  const [over] = getReflectedOver(plugin, Between, pixels);
  expect(over.length).toBeGreaterThan(20);
  // 0.4 of 255 on WebGPU, 0.6 on WebGL; 7.0 where the ray goes on as off the front
  expect(Math.abs(arraySum(over) / over.length)).toBeLessThan(5 / 255);
}

/**
 * The atoms of a layer get as much light off the sides that those in front turn to them, which the image does not show,
 * as paths cast at them bring. `pixels`: by `traceLayers`
 */
export function expectDarkSides(plugin: HeadlessPluginContext, pixels: readonly (readonly TracedPixel[])[]) {
  const over = getReflectedOver(plugin, Layers, pixels).slice(0, 16).flat();
  expect(over.length).toBeGreaterThan(100);
  // 3.6 of 255 on WebGPU, 1.2 on WebGL; 5.1 where the ray goes on as off the front, 8.9 where only a side met from
  // behind is taken for one not shown, 9.0 where the ray goes on from the texel, 20 where from behind the surface
  expect(Math.abs(arraySum(over) / over.length)).toBeLessThan(4.5 / 255);
}

/** The most a pixel's `a` is over its `b`, in any channel */
function getMostOver(pixels: readonly TracedPixel[], a: 'shaded' | 'shown', b: 'shaded' | 'shown') {
  return Math.max(...pixels.flatMap((p) => [0, 1, 2].map((c) => p[a][c] - p[b][c])));
}

/** Atoms around one, open to the viewer: most of their light is blocked from some directions */
export const Cup: readonly Atom[] = [
  [0, 0, 0],
  [-2.6, 0, 1.3],
  [2.6, 0, 1.3],
  [0, -2.6, 1.3],
  [0, 2.6, 1.3],
].map(([x, y, z]) => ({ position: [x, y, z], color: Color(0xf0f0f0) }));

/** What is left of the noise of random rays, which falls with the root of their number */
export interface Noise {
  /** after 32 rays a pixel */
  readonly rays: number;
  /** of 4 by 4 pixels together, after a ray each */
  readonly pixels: number;
}

/** The camera of `plugin`'s canvas at `share` of its distance from the scene, whose few atoms then fill the view */
export function comeCloser(plugin: HeadlessPluginContext, share = 0.5) {
  const canvas = plugin.canvas3d!;
  canvas.commit(true);
  const { position, target } = canvas.camera.state;
  canvas.camera.setState({ position: Vec3.lerp(Vec3(), target, position, share) }, 0);
}

/** The cup of atoms filling `plugin`'s canvas */
async function showCup(plugin: HeadlessPluginContext, props: Partial<IlluminationProps>, view?: ViewShare) {
  await showAtoms(plugin, Cup, { ...Quality, maxIterations: 8, ...props }, { view });
  // (the camera's move no interaction that holds the iterations back)
  plugin.canvas3d!.setProps({ userInteractionReleaseMs: 0 });
  comeCloser(plugin);
  return plugin.canvas3d!;
}

/** The noise of the light in a cup of atoms; undefined where the backend cannot trace */
export async function traceNoise(plugin: HeadlessPluginContext): Promise<Noise | undefined> {
  // the first bounce alone, the one spread: all it brings is the share of its rays that leave
  const canvas = await showCup(plugin, { bounces: 1, shadowEnable: false });
  const { frame, warmUp } = createTicks(plugin);
  await warmUp();
  const tracing = getTracingPass(plugin);
  if (!tracing) return;
  const trace = async (rays: number) => {
    await frame(true);
    for (let i = 1; i < rays; ++i) await frame();
    const { array } = await canvas.graphics.readTextureData(tracing.accumulateTarget.texture);
    return Float32Array.from({ length: array.length / 4 }, (_, i) => array[i * 4 + 3]);
  };
  const one = await trace(1);
  const few = await trace(32);
  const all = await trace(256);

  const color = await canvas.graphics.readTextureData(tracing.colorTextureOpaque);
  const background = Color.toVec3Normalized(Vec3(), Background);
  const { width, height } = color;
  const onAtom = (x: number, y: number) => Vec3.distance(texel(color, y * width + x), background) > 0.01;
  /** how far the mean light of the squares of `size` pixels a side that are on atoms is from what it goes to */
  const noise = (light: Float32Array, size: number) => {
    let squares = 0;
    let total = 0;
    for (let y0 = 0; y0 < height; y0 += size) {
      for (let x0 = 0; x0 < width; x0 += size) {
        let off = 0;
        let pixels = 0;
        for (let y = y0; y < y0 + size; ++y) {
          for (let x = x0; x < x0 + size; ++x) {
            if (!onAtom(x, y)) continue;
            off += light[y * width + x] - all[y * width + x];
            pixels += 1;
          }
        }
        if (pixels < size * size) continue;
        squares += 1;
        total += (off / pixels) ** 2;
      }
    }
    expect(squares).toBeGreaterThan(50);
    return Math.sqrt(total / squares);
  };
  return {
    rays: (noise(few, 1) / noise(one, 1)) * Math.sqrt(32),
    pixels: (noise(one, 4) / noise(one, 1)) * 4,
  };
}

/** The rays of a pixel and those of its neighbors, which the denoise averages, are spread evenly */
export function expectSpread(noise: Noise) {
  // 0.69; random rays 0.86 on WebGPU, 0.99 on WebGL
  expect(noise.rays).toBeLessThan(0.8);
  // 0.71; random rays 0.93 on WebGPU, 0.83 on WebGL
  expect(noise.pixels).toBeLessThan(0.8);
}

/** The light of a cup of atoms where one pixel in four is traced in a view that moves */
export interface Filled {
  /** how far each pixel's light is from what it goes to, as the root mean square: of the first frame, a ray a pixel */
  readonly traced: number;
  readonly filled: number;
  /** and how much brighter they are in the mean */
  readonly brighter: number;
  /** the pixels of the background with light, and those of atoms without any: none of either */
  readonly stray: number;
  /** the rays a pixel in the average, after that frame and after the next iteration: the first counts no more */
  readonly rays: readonly [number, number];
  /** the size of what is traced */
  readonly size: string;
  readonly expectedSize: string;
}

/** One pixel in four of a cup of atoms traced, the others filled in; undefined where the backend cannot trace */
export async function traceFilled(plugin: HeadlessPluginContext, view?: ViewShare): Promise<Filled | undefined> {
  let isQuarter = false;
  const next = vi.spyOn(TraceQuality.prototype, 'next').mockImplementation((_, isMoving) => {
    return { rendersPerFrame: 1, refineSteps: 1, steps: 24, isQuarter: isMoving && isQuarter };
  });
  // (asked where there is a frame rate to reach)
  const quality = { bounces: 1, shadowEnable: false, targetFps: 30 };
  try {
    const canvas = await showCup(plugin, quality, view);
    const { frame, warmUp } = createTicks(plugin);
    await warmUp();
    const tracing = getTracingPass(plugin);
    if (!tracing) return;
    const read = async () => {
      const { array } = await canvas.graphics.readTextureData(tracing.accumulateTarget.texture);
      return Float32Array.from({ length: array.length / 4 }, (_, i) => array[i * 4 + 3]);
    };
    await frame(true);
    const traced = await read();
    for (let i = 1; i < 256; ++i) await frame();
    const all = await read();
    isQuarter = true;
    await frame(true);
    const filled = await read();
    const { rays } = tracing;
    await frame();

    const color = await canvas.graphics.readTextureData(tracing.colorTextureOpaque);
    const { x, y, width, height } = canvas.camera.viewport;
    const isWebGPU = canvas.graphics.capabilities.backend === 'webgpu';
    const background = Color.toVec3Normalized(Vec3(), Background);
    const off = { traced: 0, filled: 0, brighter: 0 };
    let stray = 0;
    let pixels = 0;
    for (let i = 0; i < all.length; ++i) {
      const [px, row] = [i % color.width, Math.floor(i / color.width)];
      const py = isWebGPU ? row : color.height - 1 - row;
      if (px < x || py < y || px >= x + width || py >= y + height) continue;
      const onAtom = Vec3.distance(texel(color, i), background) > 0.01;
      if (onAtom !== filled[i] > 0) stray += 1;
      if (!onAtom) continue;
      pixels += 1;
      off.traced += (traced[i] - all[i]) ** 2;
      off.filled += (filled[i] - all[i]) ** 2;
      off.brighter += filled[i] - all[i];
    }
    expect(pixels).toBeGreaterThan(300);
    return {
      traced: Math.sqrt(off.traced / pixels),
      filled: Math.sqrt(off.filled / pixels),
      brighter: off.brighter / pixels,
      stray,
      rays: [rays, tracing.rays],
      size: `${tracing.quarterTarget.getWidth()} ${tracing.quarterTarget.getHeight()}`,
      expectedSize: `${Math.ceil(color.width / 2)} ${Math.ceil(color.height / 2)}`,
    };
  } finally {
    next.mockRestore();
  }
}

/** Those filled in are as good as traced ones for a frame, and no part of the image at rest */
export function expectFilledIn({ traced, filled, brighter, stray, rays, size, expectedSize }: Filled) {
  // 0.44 and 0.51 on WebGPU, 0.42 and 0.59 on WebGL (in part of the canvas)
  expect(filled / traced).toBeLessThan(0.75);
  // 0.007 at the most on WebGPU, 0.025 on WebGL
  expect(Math.abs(brighter)).toBeLessThan(0.05);
  expect(stray).toBe(0);
  expect(rays).toEqual([1, 1]);
  expect(size).toBe(expectedSize);
}

/**
 * How far the image of a cup of atoms is from what it goes to (after 256 rays a pixel, not denoised), as the root mean
 * square of the pixels on atoms
 */
export interface Denoised {
  /** after a ray a pixel, not denoised and denoised */
  readonly few: readonly [traced: number, denoised: number];
  /** after 64 rays a pixel, not denoised and denoised */
  readonly many: readonly [traced: number, denoised: number];
}

/** What the denoise makes of the image of a cup of atoms; undefined where the backend cannot trace */
export async function traceDenoised(plugin: HeadlessPluginContext): Promise<Denoised | undefined> {
  // (the noise of the lights' shadows would hide much of what a fixed threshold blurs)
  const canvas = await showCup(plugin, { shadowEnable: false });
  const { frame, warmUp } = createTicks(plugin);
  await warmUp();
  const tracing = getTracingPass(plugin);
  if (!tracing) return;
  const image = async (rays: number, denoise: boolean) => {
    canvas.setProps({ illumination: { ...canvas.props.illumination, denoise } });
    await warmUp();
    await frame(true);
    for (let i = 1; i < rays; ++i) await frame();
    return canvas.graphics.readTextureData(tracing.composeTarget.texture);
  };
  const all = await image(256, false);
  const color = await canvas.graphics.readTextureData(tracing.colorTextureOpaque);
  const background = Color.toVec3Normalized(Vec3(), Background);
  const error = async (rays: number, denoise: boolean) => {
    const data = await image(rays, denoise);
    let pixels = 0;
    let total = 0;
    for (let i = 0; i < color.width * color.height; ++i) {
      if (Vec3.distance(texel(color, i), background) < 0.01) continue;
      pixels += 1;
      total += Vec3.squaredDistance(texel(data, i), texel(all, i));
    }
    return Math.sqrt(total / pixels);
  };
  return {
    few: [await error(1, false), await error(1, true)],
    many: [await error(64, false), await error(64, true)],
  };
}

/** The denoise takes most of the noise of a few rays, and still helps once there is little of it left */
export function expectDenoisedImage({ few, many }: Denoised) {
  // 0.14 on WebGPU, 0.15 on WebGL; 0.36 and 0.37 by the first of the passes alone
  expect(few[1] / few[0]).toBeLessThan(0.3);
  // 0.74 on WebGPU, 0.71 on WebGL; 1.3 and 1.2 by a threshold that does not fall with the rays
  expect(many[1] / many[0]).toBeLessThan(0.9);
}
