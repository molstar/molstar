/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { GeometryUtils } from '@molstar/graphics/geo/geometry/geometry';
import { Cylinders } from '@molstar/graphics/geo/geometry/cylinders/cylinders';
import { Image } from '@molstar/graphics/geo/geometry/image/image';
import { Lines } from '@molstar/graphics/geo/geometry/lines/lines';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { Points } from '@molstar/graphics/geo/geometry/points/points';
import { Spheres } from '@molstar/graphics/geo/geometry/spheres/spheres';
import { Text } from '@molstar/graphics/geo/geometry/text/text';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { createSignatureProgramItem, type GlobalDefines, type ObjectSignature } from '@molstar/graphics/gl/precompile';
import { createContext } from '@molstar/graphics/gl/webgl/context';
import { createWebGPUContext } from '@molstar/graphics/gl/webgpu/context';
import { getTargetKey, type WebGPUTargetDescriptor } from '@molstar/graphics/gl/webgpu/render-pass';
import { getGeometrySignatures, NoSignatureLayers, type SignatureContext } from '@molstar/graphics/repr/signatures';
import { createGl } from '../../gl/_test/gl.shim.js';
import { createStubDevice } from '../../gl/_test/stub-gpu.js';

/** The kinds with a precompile list on both backends (direct volumes have none on WebGL1, the shim's) */
const Kinds: { [k: string]: GeometryUtils<any> } = {
  mesh: Mesh.Utils,
  spheres: Spheres.Utils,
  cylinders: Cylinders.Utils,
  lines: Lines.Utils,
  points: Points.Utils,
  text: Text.Utils,
  image: Image.Utils,
};

const Plane = {
  type: 'plane',
  invert: false,
  position: Vec3(),
  rotation: { axis: Vec3.create(1, 0, 0), angle: 0 },
  scale: Vec3.create(1, 1, 1),
  transform: Mat4.identity(),
};

/** What objects are drawn with, one after the other: plain, clipped by a plane, x-ray shaded */
const Props = [{}, { clip: { variant: 'pixel', objects: [Plane] } }, { xrayShaded: true }];

/** Colors of a chain, an element and a residue in each copy; with a palette; smoothed where the kind is */
const Colors: SignatureContext['color'][] = [
  { types: ['uniform'], palette: false, preferSmoothing: false },
  { types: ['instance'], palette: false, preferSmoothing: false },
  { types: ['group'], palette: true, preferSmoothing: false },
  { types: ['groupInstance'], palette: false, preferSmoothing: true },
];

const Layers = [NoSignatureLayers, { ...NoSignatureLayers, overpaint: true, emissive: true, substance: true }];

const Globals: GlobalDefines[] = [
  { dLightCount: 1, dColorMarker: true, dLinearColor: false, dEnvironment: 'off' },
  { dLightCount: 2, dColorMarker: true, dLinearColor: true, dEnvironment: 'off' },
];

function getSignatures(kind: string, graphics: GraphicsContext) {
  const utils = Kinds[kind];
  const signatures: ObjectSignature[] = [];
  for (const props of Props) {
    for (const color of Colors) {
      for (const layers of Layers) {
        const ctx: SignatureContext = { graphics, color, size: { types: ['uniform'] }, layers };
        signatures.push(...getGeometrySignatures(utils, { ...PD.getDefaultValues(utils.Params), ...props }, ctx));
      }
    }
  }
  return signatures;
}

const Variants = ['color', 'tracing', 'emissive', 'pick', 'depth', 'marking'] as const;

const ColorFormats: GPUTextureFormat[] = ['rgba8unorm'];
const Target: WebGPUTargetDescriptor = {
  key: getTargetKey(ColorFormats),
  colorFormats: ColorFormats,
  hasStencil: false,
};

/** What each of `Variants` makes for the objects of `kind`, by `take` after its requests: each object with either globals */
function countPrograms(kind: string, graphics: GraphicsContext, take: () => number) {
  const items = getSignatures(kind, graphics).flatMap((signature) =>
    Globals.map((globals) => createSignatureProgramItem(graphics, signature, 'blended', globals)!),
  );
  take();
  const counts = Variants.map((variant) => {
    graphics.resources.preparePipelines(items.map((item) => ({ item, variant, state: {}, target: Target })));
    return take();
  });
  graphics.destroy();
  return counts;
}

function countWebGPU(kind: string) {
  const device = createStubDevice();
  const modules = vi.spyOn(device, 'createShaderModule');
  return countPrograms(kind, createWebGPUContext(device, { width: 16, height: 16 }), () => {
    const texts = new Set(modules.mock.calls.map(([{ code }]) => code));
    modules.mockClear();
    return texts.size;
  });
}

function countWebGL(kind: string) {
  const gl = createGl(16, 16, {});
  const programs = vi.spyOn(gl, 'createProgram');
  return countPrograms(kind, createContext(gl), () => {
    const count = programs.mock.calls.length;
    programs.mockClear();
    return count;
  });
}

/**
 * The programs of a fixed list of objects: each takes about a tenth of a second to compile, the first time it is drawn.
 * More of them are a decision, not a side effect of a change: a define without effect in a variant belongs in
 * `ShaderCode.ignoreDefine`, a value that changes while an app runs in a uniform
 */
describe('the count of programs', () => {
  // of `Variants`. In pick, depth and marking one for each of `Props`, whatever the colors, layers and lights (lines,
  // points and text have no x-ray shading; an image's texels, by its palette and filtering, decide what it covers);
  // x-ray shading shows in what glows on WebGPU alone
  it.each([
    ['mesh', [36, 36, 36, 3, 3, 3], [36, 36, 24, 3, 3, 3]],
    ['spheres', [36, 36, 36, 3, 3, 3], [36, 36, 24, 3, 3, 3]],
    ['cylinders', [36, 36, 36, 3, 3, 3], [36, 36, 24, 3, 3, 3]],
    ['lines', [24, 24, 24, 2, 2, 2], [24, 24, 24, 2, 2, 2]],
    ['points', [24, 24, 24, 2, 2, 2], [24, 24, 24, 2, 2, 2]],
    ['text', [24, 24, 24, 2, 2, 2], [24, 24, 24, 2, 2, 2]],
    ['image', [16, 16, 8, 4, 4, 4], [24, 24, 24, 4, 4, 4]],
  ])('of %s', (kind, webgpu, webgl) => {
    expect({ webgpu: countWebGPU(kind), webgl: countWebGL(kind) }).toEqual({ webgpu, webgl });
  });
});
