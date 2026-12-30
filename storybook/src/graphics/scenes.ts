/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the Graphics stories draw, made up in code: a small scene for each geometry and the shapes the effects are
// shown on.

import { Mat4, Tensor, Vec3 } from '@molstar/core/math/linear-algebra';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { Color } from '@molstar/core/util/color';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CylindersBuilder } from '@molstar/graphics/geo/geometry/cylinders/cylinders-builder';
import { int32ToFloatBits } from '@molstar/graphics/geo/geometry/center-group';
import { GaussianSplats } from '@molstar/graphics/geo/geometry/gaussian-splats/gaussian-splats';
import { setSplat } from '@molstar/graphics/geo/geometry/gaussian-splats/splat-data';
import { Geometry } from '@molstar/graphics/geo/geometry/geometry';
import { LinesBuilder, StripLinesBuilder } from '@molstar/graphics/geo/geometry/lines/lines-builder';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { MeshBuilder } from '@molstar/graphics/geo/geometry/mesh/mesh-builder';
import { PointsBuilder } from '@molstar/graphics/geo/geometry/points/points-builder';
import { SpheresBuilder } from '@molstar/graphics/geo/geometry/spheres/spheres-builder';
import { TextBuilder } from '@molstar/graphics/geo/geometry/text/text-builder';
import { createTubeMesh } from '@molstar/graphics/geo/geometry/tubes/tube-mesh';
import { Tubes, TubeStride } from '@molstar/graphics/geo/geometry/tubes/tubes';
import { Box } from '@molstar/graphics/geo/primitive/box';
import { DodecahedronCage } from '@molstar/graphics/geo/primitive/dodecahedron';
import { Sphere } from '@molstar/graphics/geo/primitive/sphere';
import { SpikedBall } from '@molstar/graphics/geo/primitive/spiked-ball';
import { Torus } from '@molstar/graphics/geo/primitive/torus';
import * as Shape from '@molstar/graphics/geo/shape/shape';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { TubeProfile } from '@molstar/graphics/gl/quad-indices';
import type { Representation, RepresentationProvider } from '@molstar/graphics/repr/representation';
import { ShapeRepresentation } from '@molstar/graphics/repr/shape/representation';
import { DirectVolumeRepresentationProvider } from '@molstar/graphics/repr/volume/direct-volume';
import { SliceRepresentationProvider } from '@molstar/graphics/repr/volume/slice';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { BuiltInColorThemes } from '@molstar/graphics/theme/color/catalog';
import { SizeTheme } from '@molstar/graphics/theme/size';
import { BuiltInSizeThemes } from '@molstar/graphics/theme/size/catalog';
import { Theme } from '@molstar/graphics/theme/theme';
import { CustomProperties } from '@molstar/model/model/custom-property';
import type { Volume } from '@molstar/model/model/volume';
import { makeVolume } from './splat-volumes.js';

export const Palette = [0x3b7dd8, 0xe8743b, 0x4cae6e, 0xc9529b, 0xf0b429, 0x7a5fc7, 0x2fa8a8, 0xd64550].map((c) =>
  Color(c),
);

type Repr = Representation.Any;

interface ShapeOptions {
  colors?: readonly Color[];
  size?: number;
  props?: object;
  /** the names of the groups */
  names?: readonly string[];
}

/** `geometry` drawn, a colour of `colors` a group in turn */
export async function shape<G extends Geometry>(name: string, geometry: G, options: ShapeOptions = {}): Promise<Repr> {
  const { colors = Palette, size = 1, props = {}, names } = options;
  const repr = ShapeRepresentation<{}, G, Geometry.Params<G>>(
    () =>
      Shape.create(
        name,
        {},
        geometry,
        (g) => colors[g % colors.length],
        () => size,
        (g) => names?.[g] ?? `${name} ${g + 1}`,
      ),
    Geometry.getUtils(geometry),
  );
  await repr.createOrUpdate(props as Partial<PD.Values<Geometry.Params<G>>>, {}).run();
  return repr as unknown as Repr;
}

const at = (x: number, y: number, z: number, scale: number | Vec3 = 1) => {
  const m = Mat4.fromTranslation(Mat4(), Vec3.create(x, y, z));
  return typeof scale === 'number' ? Mat4.scaleUniformly(m, m, scale) : Mat4.scale(m, m, scale);
};

/** Spheres on a grid of `n` a side, a group each */
export function sphereGrid(n: number, spacing: number) {
  const builder = SpheresBuilder.create(n ** 3, 1);
  const p = (i: number) => (i - (n - 1) / 2) * spacing;
  for (let i = 0; i < n ** 3; ++i) builder.add(p(i % n), p(Math.floor(i / n) % n), p(Math.floor(i / (n * n))), i);
  return builder.getSpheres();
}

function cylinderStar() {
  const builder = CylindersBuilder.create(8, 1);
  for (let i = 0; i < 8; ++i) {
    const a = (i * Math.PI) / 4;
    builder.add(0, 0, 0, Math.cos(a) * 5, Math.sin(a) * 5, i % 2 ? -2 : 2, 1, true, true, 2, i);
  }
  return builder.getCylinders();
}

/** Three waves in planes, a profile each: round, rounded and square */
function waveTubes(graphics: GraphicsContext): Mesh | Tubes {
  const n = 9;
  const data = new Float32Array(3 * n * TubeStride);
  const words = new Int32Array(data.buffer);
  const profiles = [TubeProfile.elliptical, TubeProfile.rounded, TubeProfile.square];
  profiles.forEach((profile, t) => {
    for (let i = 0; i < n; ++i) {
      const o = (t * n + i) * TubeStride;
      data[o] = (i - (n - 1) / 2) * 1.2;
      data[o + 1] = (1 - t) * 2.6 + Math.sin(i * 1.3) * 0.7;
      words[o + 3] = t;
      // across the tube: out of the wave's plane
      data[o + 6] = 1;
      data[o + 7] = profile === TubeProfile.elliptical ? 0.5 : 1;
      data[o + 8] = profile === TubeProfile.elliptical ? 0.5 : 0.25;
      data[o + 9] =
        Math.min(2, i) | (Math.min(2, n - 1 - i) << 2) | (i === 0 ? 16 : 0) | (i === n - 1 ? 32 : 0) | (profile << 6);
      data[o + 11] = 0.5;
    }
  });
  if (graphics.capabilities.backend !== 'webgpu') {
    // tubes are WebGPU's alone: elsewhere the triangles of the same surface
    const { vertices, indices, normals, groups, vertexCount, triangleCount } = createTubeMesh(data, 3 * n, 0);
    return Mesh.create(vertices, indices, normals, groups, vertexCount, triangleCount);
  }
  const tubes = Tubes.create(data, 3 * n);
  tubes.setBoundingSphere(Sphere3D.create(Vec3(), 6.5));
  return tubes;
}

function helixLines() {
  const strips = StripLinesBuilder.create(256, 16);
  for (let s = 0; s < 4; ++s) {
    strips.start(s);
    for (let i = 0; i <= 60; ++i) {
      const a = (i / 60) * 4 * Math.PI + (s * Math.PI) / 2;
      strips.add(Math.cos(a) * 2, (i / 60 - 0.5) * 7, Math.sin(a) * 2);
    }
    strips.end();
  }
  return strips.getLines();
}

function cageLines() {
  const builder = LinesBuilder.create();
  builder.addCage(at(0, 0, 0, 4), DodecahedronCage(), 5);
  return builder.getLines();
}

/** `i` of `count` points spread evenly over the unit sphere */
function onSphere(i: number, count: number) {
  const y = 1 - (2 * i + 1) / count;
  const r = Math.sqrt(1 - y * y);
  const a = i * Math.PI * (3 - Math.sqrt(5));
  return Vec3.create(Math.cos(a) * r, y, Math.sin(a) * r);
}

function pointSphere(count: number, radius: number) {
  const builder = PointsBuilder.create(count, 1);
  for (let i = 0; i < count; ++i) {
    const [x, y, z] = onSphere(i, count);
    builder.add(x * radius, y * radius, z * radius, Math.floor((y + 1) * 3.99));
  }
  return builder.getPoints();
}

function words(props: object) {
  const builder = TextBuilder.create(props, 5, 1);
  ['Mol*', 'labels', 'in space', 'αβγ', '5 Å'].forEach((text, i) => {
    const a = (i / 5) * 2 * Math.PI + 0.3;
    builder.add(text, Math.cos(a) * 3.2, Math.sin(a) * 2.6, 0, 1, 1, i);
  });
  return builder.getText();
}

export const SolidNames = ['the sphere', 'the box', 'the torus', 'the spiked ball'];

/** A sphere, a box, a torus and a spiked ball on a plate: what the effects are shown on; a group each */
export function solids(plate = true) {
  const state = MeshBuilder.createState();
  const add = (group: number, m: Mat4, primitive: Parameters<typeof MeshBuilder.addPrimitive>[2]) => {
    state.currentGroup = group;
    MeshBuilder.addPrimitive(state, m, primitive);
  };
  add(0, at(-2.2, 1.4, -2), Sphere(3));
  add(1, at(2, 1.1, -2, 2.2), Box());
  add(2, at(-1.8, 1.5, 2, 1.1), Torus({ tubularSegments: 64, radialSegments: 32, tube: 0.35 }));
  add(3, at(2.2, 1.4, 1.8, 0.45), SpikedBall(3));
  if (plate) add(4, at(0, -0.2, 0, Vec3.create(11, 0.4, 11)), Box());
  return MeshBuilder.getMesh(state);
}

export const SolidColors = [Palette[0], Palette[1], Palette[2], Palette[3], Color(0xe4e4e0)];

export const solidsShape = (props: object = {}) =>
  shape('solids', solids(), { colors: SolidColors, names: [...SolidNames, 'the plate'], props });

/** Splats on a sphere: flat ellipsoids along it, sorted and blended */
function splatBall(count: number, radius: number) {
  const { positionGroup, splatData } = GaussianSplats.createArrays(count);
  for (let i = 0; i < count; ++i) {
    const [x, y, z] = onSphere(i, count);
    const group = Math.floor((y + 1) * 3.99);
    positionGroup.set([x * radius, y * radius, z * radius, int32ToFloatBits(group)], i * 4);
    // the turn of z to the normal
    const w = 1 + z;
    const l = Math.hypot(-y, x, w) || 1;
    setSplat(splatData, i, Math.log(0.42), Math.log(0.14), Math.log(0.03), -y / l, x / l, 0, w / l, 0.85);
  }
  return GaussianSplats.create(positionGroup, splatData, count);
}

/** Three blobs on a grid of `n` a side */
export function blobs(n: number): Volume {
  const space = Tensor.Space([n, n, n], [2, 1, 0], Float32Array);
  const data = new Float32Array(n ** 3);
  const c = n / 2;
  const list = [
    [c - n / 6, c, c, n / 9],
    [c + n / 6, c, c - n / 8, n / 11],
    [c, c + n / 5, c + n / 8, n / 13],
  ];
  let min = Infinity;
  let max = -Infinity;
  let sum = 0;
  let squares = 0;
  for (let i = 0; i < n ** 3; ++i) {
    const [x, y, z] = [Math.floor(i / (n * n)), Math.floor(i / n) % n, i % n];
    let v = 0;
    for (const [a, b, d, s] of list) v += Math.exp(-((x - a) ** 2 + (y - b) ** 2 + (z - d) ** 2) / (2 * s * s));
    data[space.dataOffset(x, y, z)] = v;
    min = Math.min(min, v);
    max = Math.max(max, v);
    sum += v;
    squares += v * v;
  }
  const mean = sum / data.length;
  return {
    label: 'blobs',
    grid: {
      transform: { kind: 'matrix', matrix: Mat4.identity() },
      cells: Tensor.create(space, Tensor.Data1(data)),
      stats: { min, max, mean, sigma: Math.sqrt(squares / data.length - mean * mean) },
    },
    instances: [{ transform: Mat4.identity() }],
    sourceData: { kind: 'made-up', name: 'blobs', data: {} },
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
    _localPropertyData: Object.create(null),
  };
}

let registries: { colorThemeRegistry: ColorTheme.Registry; sizeThemeRegistry: SizeTheme.Registry } | undefined;
function getRegistries() {
  if (!registries) {
    const colorThemeRegistry = ColorTheme.createRegistry();
    for (const p of Object.values(BuiltInColorThemes)) colorThemeRegistry.add(p as ColorTheme.Provider<any, any, any>);
    const sizeThemeRegistry = SizeTheme.createRegistry();
    for (const p of Object.values(BuiltInSizeThemes)) sizeThemeRegistry.add(p as SizeTheme.Provider<any, any>);
    registries = { colorThemeRegistry, sizeThemeRegistry };
  }
  return registries;
}

export async function volume<P extends PD.Params>(
  graphics: GraphicsContext,
  provider: RepresentationProvider<Volume, P>,
  data: Volume,
  props: Partial<PD.Values<P>>,
): Promise<Repr> {
  const themes = getRegistries();
  const repr = provider.factory({ graphics, ...themes }, provider.getParams);
  const { defaultColorTheme: c, defaultSizeTheme: s } = provider;
  repr.setTheme(
    Theme.create(
      themes,
      { volume: data, locationKinds: provider.locationKinds },
      { colorTheme: { name: c.name, params: c.props ?? {} }, sizeTheme: { name: s.name, params: s.props ?? {} } },
    ),
  );
  await repr.createOrUpdate(props, data).run();
  return repr as unknown as Repr;
}

export interface GeometryKind {
  name: string;
  text: string;
  /** its size's range, where it has one */
  size?: [min: number, max: number, value: number];
  objects: (graphics: GraphicsContext, props: object) => Promise<Repr[]>;
  /** dark behind it */
  dark?: boolean;
  /** `Scene.zoom` */
  zoom?: number;
}

export const Geometries = {
  spheres: {
    name: 'Spheres',
    text: 'Exact at any distance: ray cast in the shader, no triangles.',
    size: [0.1, 1.5, 0.9],
    objects: async (_, props) => [await shape('sphere', sphereGrid(3, 2.4), { props })],
  },
  cylinders: {
    name: 'Cylinders',
    text: 'Ray cast like the spheres, with flat, round or no caps.',
    size: [0.1, 1.5, 0.6],
    objects: async (_, props) => [await shape('cylinder', cylinderStar(), { props })],
  },
  tubes: {
    name: 'Tubes',
    zoom: 1.2,
    text: 'Swept along control points: in the shader on WebGPU, as triangles on WebGL2.',
    objects: async (graphics, props) => [
      await shape('tube', waveTubes(graphics), {
        names: ['round', 'rounded', 'square'],
        props: { doubleSided: true, ...props },
      }),
    ],
  },
  mesh: {
    name: 'Mesh',
    zoom: 1.3,
    text: 'Triangles, for any other surface.',
    objects: async (_, props) => [await shape('solid', solids(false), { names: SolidNames, props })],
  },
  lines: {
    name: 'Lines',
    text: 'Of a constant width on screen; strips are joined at their turns.',
    size: [1, 10, 3],
    objects: async (_, props) => [
      await shape('helix', helixLines(), { props }),
      await shape('cage', cageLines(), { props }),
    ],
  },
  points: {
    name: 'Points',
    text: 'Squares, circles or rings of a constant size on screen.',
    size: [1, 16, 6],
    objects: async (_, props) => [
      await shape('ring', pointSphere(1500, 4), { props: { pointStyle: 'circle', ...props } }),
    ],
  },
  text: {
    name: 'Text',
    zoom: 1.2,
    text: 'Labels that face the viewer, sharp at any size.',
    size: [0.3, 3, 1.3],
    objects: async (_, props) => [await shape('label', words(props), { props })],
  },
  image: {
    name: 'Image',
    zoom: 1.5,
    text: 'A picture in space, here a slice through a volume.',
    objects: async (graphics, props) => [
      await volume(graphics, SliceRepresentationProvider, blobs(48), {
        dimension: { name: 'relativeZ', params: 0.5 },
        ...props,
      }),
    ],
  },
  directVolume: {
    name: 'Direct volume',
    zoom: 1.6,
    text: 'A grid of values, marched through ray by ray.',
    objects: async (graphics, props) => [
      await volume(graphics, DirectVolumeRepresentationProvider, blobs(48), { ...props }),
    ],
  },
  splats: {
    name: 'Gaussian splats',
    text: 'Soft ellipsoids, sorted and blended back to front.',
    objects: async (_, props) => [await shape('band', splatBall(2500, 4), { props })],
  },
  light: {
    name: 'Splats that add light',
    text: 'The same splats summed instead of sorted, as in a fluorescence image.',
    dark: true,
    zoom: 1.5,
    objects: async (_, props) => {
      const data = makeVolume('cell', 16000);
      const channels = [Color(0x35e0a0), Color(0x5a78ff), Color(0xff8a30)].map((color, i) => ({
        window: [0, [0.6, 1, 0.8][i]] as [number, number],
        color,
      }));
      return [
        await shape('cell', data.createSplats(), {
          names: data.groups.map((g) => g.name),
          props: { light: { name: 'on', params: { channels } }, ...props },
        }),
      ];
    },
  },
} satisfies Record<string, GeometryKind>;
export type GeometryName = keyof typeof Geometries;
