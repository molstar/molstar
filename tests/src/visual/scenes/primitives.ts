/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Cylinders } from '@molstar/graphics/geo/geometry/cylinders/cylinders';
import { CylindersBuilder } from '@molstar/graphics/geo/geometry/cylinders/cylinders-builder';
import { Geometry } from '@molstar/graphics/geo/geometry/geometry';
import { Lines } from '@molstar/graphics/geo/geometry/lines/lines';
import { LinesBuilder, StripLinesBuilder } from '@molstar/graphics/geo/geometry/lines/lines-builder';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { MeshBuilder } from '@molstar/graphics/geo/geometry/mesh/mesh-builder';
import { Points } from '@molstar/graphics/geo/geometry/points/points';
import { GaussianSplats } from '@molstar/graphics/geo/geometry/gaussian-splats/gaussian-splats';
import { encodeSplatSh, setSplat } from '@molstar/graphics/geo/geometry/gaussian-splats/splat-data';
import { int32ToFloatBits } from '@molstar/graphics/geo/geometry/center-group';
import { createSogMeansReader } from '@molstar/model/formats/shape/gaussian-splat/sog';
import { PointsBuilder } from '@molstar/graphics/geo/geometry/points/points-builder';
import { Spheres } from '@molstar/graphics/geo/geometry/spheres/spheres';
import { SpheresBuilder } from '@molstar/graphics/geo/geometry/spheres/spheres-builder';
import { Text } from '@molstar/graphics/geo/geometry/text/text';
import { TextBuilder } from '@molstar/graphics/geo/geometry/text/text-builder';
import { Box, BoxCage } from '@molstar/graphics/geo/primitive/box';
import { DodecahedronCage } from '@molstar/graphics/geo/primitive/dodecahedron';
import { Sphere } from '@molstar/graphics/geo/primitive/sphere';
import { SpikedBall } from '@molstar/graphics/geo/primitive/spiked-ball';
import { Torus } from '@molstar/graphics/geo/primitive/torus';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { packIntToRGBArray } from '@molstar/core/util/number-packing';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { TextureMesh } from '@molstar/graphics/geo/geometry/texture-mesh/texture-mesh';
import * as Shape from '@molstar/graphics/geo/shape/shape';
import { Representation } from '@molstar/graphics/repr/representation';
import { ShapeRepresentation } from '@molstar/graphics/repr/shape/representation';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';

export const Palette = [
  Color(0xe41a1c),
  Color(0x377eb8),
  Color(0x4daf4a),
  Color(0x984ea3),
  Color(0xff7f00),
  Color(0xffd92f),
  Color(0xa65628),
  Color(0xf781bf),
];

export interface ShapeOptions<G extends Geometry> {
  colors?: readonly Color[];
  size?: number;
  transforms?: Mat4[];
  props?: Partial<PD.Values<Geometry.Params<G>>>;
}

/** Per-group colors (cycling through `colors`) and optional instancing via `transforms` */
export async function shapeRepr<G extends Geometry>(
  name: string,
  geometry: G,
  options: ShapeOptions<G> = {},
): Promise<Representation.Any> {
  const colors = options.colors ?? Palette;
  const size = options.size ?? 1;
  const repr = ShapeRepresentation<{}, G, Geometry.Params<G>>(
    () =>
      Shape.create(
        name,
        {},
        geometry,
        (g) => colors[g % colors.length],
        () => size,
        () => name,
        options.transforms,
      ),
    Geometry.getUtils(geometry),
  );
  await repr.createOrUpdate(options.props ?? {}, {}).run();
  return repr as unknown as Representation.Any;
}

export function rowTransforms(count: number, spacing: number): Mat4[] {
  const transforms: Mat4[] = [];
  const offset = ((count - 1) * spacing) / 2;
  for (let i = 0; i < count; ++i) {
    transforms.push(Mat4.fromTranslation(Mat4(), Vec3.create(i * spacing - offset, 0, 0)));
  }
  return transforms;
}

/** Translations on an n x n x n grid about the origin */
export function gridTransforms(n: number, spacing: number): Mat4[] {
  const transforms: Mat4[] = [];
  const offset = ((n - 1) * spacing) / 2;
  for (let i = 0; i < n; ++i) {
    for (let j = 0; j < n; ++j) {
      for (let k = 0; k < n; ++k) {
        transforms.push(
          Mat4.fromTranslation(Mat4(), Vec3.create(i * spacing - offset, j * spacing - offset, k * spacing - offset)),
        );
      }
    }
  }
  return transforms;
}

function translateScale(x: number, y: number, z: number, s: number) {
  const t = Mat4.fromTranslation(Mat4(), Vec3.create(x, y, z));
  return Mat4.scaleUniformly(t, t, s);
}

/** Sphere, box, torus and spiked ball in a 2x2 layout, one group each */
export function meshPrimitives(): Mesh {
  const state = MeshBuilder.createState();
  state.currentGroup = 0;
  MeshBuilder.addPrimitive(state, translateScale(-2, 2, 0, 1.6), Sphere(3));
  state.currentGroup = 1;
  MeshBuilder.addPrimitive(state, translateScale(2, 2, 0, 1.6), Box());
  state.currentGroup = 2;
  MeshBuilder.addPrimitive(
    state,
    translateScale(-2, -2, 0, 1.2),
    Torus({ tubularSegments: 48, radialSegments: 24, tube: 0.35 }),
  );
  state.currentGroup = 3;
  MeshBuilder.addPrimitive(state, translateScale(2, -2, 0, 1), SpikedBall(3));
  return MeshBuilder.getMesh(state);
}

/**
 * A ladder of distances for a camera at the origin looking down -z (vertical field of view `fov` radians): a 3x3 grid
 * of the same cluster (a spiked ball in front of a slab), cell `i` (row-major from the top left) at a distance of
 * `distance * 2^i` and scaled with it, so that every cell looks alike on screen and only what depends on the size in
 * the world (SSAO's levels) differs from cell to cell
 */
export function meshDistanceLadder(distance: number, fov: number): Mesh {
  const state = MeshBuilder.createState();
  const t = Math.tan(fov / 2);
  for (let i = 0; i < 9; ++i) {
    const d = distance * Math.pow(2, i);
    const x = (((i % 3) - 1) * 2 * t * d) / 3;
    const y = ((1 - Math.floor(i / 3)) * 2 * t * d) / 3;
    state.currentGroup = i;
    MeshBuilder.addPrimitive(state, translateScale(x, y, -d, 0.1 * t * d), SpikedBall(3));
    const slab = Mat4.fromTranslation(Mat4(), Vec3.create(x, y, -1.2 * d));
    Mat4.scale(slab, slab, Vec3.create(0.55 * t * d, 0.55 * t * d, 0.05 * t * d));
    MeshBuilder.addPrimitive(state, slab, Box());
  }
  return MeshBuilder.getMesh(state);
}

export function meshBox(size: number): Mesh {
  const state = MeshBuilder.createState();
  state.currentGroup = 0;
  MeshBuilder.addPrimitive(state, translateScale(0, 0, 0, size), Box());
  return MeshBuilder.getMesh(state);
}

/** Thin slab behind the xy-plane, e.g. to receive shadows and occlusion */
export function meshBackdrop(size: number, z: number): Mesh {
  const state = MeshBuilder.createState();
  state.currentGroup = 0;
  const t = Mat4.fromTranslation(Mat4(), Vec3.create(0, 0, z));
  Mat4.scale(t, t, Vec3.create(size, size, 0.2));
  MeshBuilder.addPrimitive(state, t, Box());
  return MeshBuilder.getMesh(state);
}

export function meshTorus(radius: number): Mesh {
  const state = MeshBuilder.createState();
  state.currentGroup = 0;
  MeshBuilder.addPrimitive(
    state,
    translateScale(0, 0, 0, radius),
    Torus({ tubularSegments: 64, radialSegments: 32, tube: 0.3 }),
  );
  return MeshBuilder.getMesh(state);
}

/** n x n x n grid of spheres, one group per sphere */
export function sphereGrid(n: number, spacing: number): Spheres {
  const builder = SpheresBuilder.create(n * n * n, 1);
  const offset = ((n - 1) * spacing) / 2;
  let g = 0;
  for (let i = 0; i < n; ++i) {
    for (let j = 0; j < n; ++j) {
      for (let k = 0; k < n; ++k) {
        builder.add(i * spacing - offset, j * spacing - offset, k * spacing - offset, g++);
      }
    }
  }
  return builder.getSpheres();
}

/**
 * `sphereGrid` from quantized centers (`Spheres.fromSites`: int16 by an origin and a scale, exact for spacings of
 * multiples of 0.25), its floats where `graphics` draws no sites (WebGL1)
 */
export function sphereSitesGrid(n: number, spacing: number, graphics: GraphicsContext): Spheres {
  if (!Spheres.isSitesSupported(graphics)) return sphereGrid(n, spacing);
  const offset = ((n - 1) * spacing) / 2;
  const origin = Vec3.create(-offset, -offset, -offset);
  const scale = 0.25;
  const data = new Int16Array(n * n * n * 4);
  let g = 0;
  for (let i = 0; i < n; ++i) {
    for (let j = 0; j < n; ++j) {
      for (let k = 0; k < n; ++k) {
        data.set([(i * spacing) / scale, (j * spacing) / scale, (k * spacing) / scale, 0], g * 4);
        g++;
      }
    }
  }
  return Spheres.fromSites({ data, origin, scale }, n * n * n);
}

/** Cylinders from the origin along 8 directions with alternating caps */
export function cylinderStar(length: number): Cylinders {
  const builder = CylindersBuilder.create(8, 1);
  for (let i = 0; i < 8; ++i) {
    const a = (i * Math.PI) / 4;
    const x = Math.cos(a) * length,
      y = Math.sin(a) * length,
      z = (i % 2 === 0 ? 1 : -1) * length * 0.3;
    builder.add(0, 0, 0, x, y, z, 1, i % 2 === 0, true, 2, i);
  }
  return builder.getCylinders();
}

/** Short cylinders on an n x n x n grid, tilted along the diagonal, with alternating caps */
export function cylinderGrid(n: number, spacing: number, length: number): Cylinders {
  const builder = CylindersBuilder.create(n * n * n, 1);
  const offset = ((n - 1) * spacing) / 2;
  const d = length / 2 / Math.sqrt(3);
  let g = 0;
  for (let i = 0; i < n; ++i) {
    for (let j = 0; j < n; ++j) {
      for (let k = 0; k < n; ++k) {
        const x = i * spacing - offset,
          y = j * spacing - offset,
          z = k * spacing - offset;
        builder.add(x - d, y - d, z - d, x + d, y + d, z + d, 1, g % 2 === 0, true, 2, g);
        g += 1;
      }
    }
  }
  return builder.getCylinders();
}

/** Cylinders on an n x n x n grid along the axes and the diagonals in turn, with no cap, either or both in turn */
export function cylinderThicket(n: number, spacing: number, length: number): Cylinders {
  const directions = [
    [0, 0, 1],
    [1, 0, 0],
    [0.6, 0.64, 0.48],
    [0, 1, 0],
    [-0.36, 0.48, 0.8],
  ];
  const builder = CylindersBuilder.create(n * n * n, 1);
  const offset = ((n - 1) * spacing) / 2;
  for (let g = 0; g < n * n * n; ++g) {
    const x = (g % n) * spacing - offset;
    const y = (Math.floor(g / n) % n) * spacing - offset;
    const z = Math.floor(g / (n * n)) * spacing - offset;
    const [dx, dy, dz] = directions[(g + 2 * Math.floor(g / n) + Math.floor(g / (n * n))) % 5].map(
      (v) => (v * length) / 2,
    );
    builder.add(x - dx, y - dy, z - dz, x + dx, y + dy, z + dz, 1, g % 2 === 0, g % 4 < 2, 2, g);
  }
  return builder.getCylinders();
}

/** Points on a Fibonacci sphere */
export function pointSphere(count: number, radius: number): Points {
  const builder = PointsBuilder.create(count, 1);
  const golden = Math.PI * (3 - Math.sqrt(5));
  for (let i = 0; i < count; ++i) {
    const y = 1 - (i / (count - 1)) * 2;
    const r = Math.sqrt(1 - y * y);
    const t = golden * i;
    builder.add(Math.cos(t) * r * radius, y * radius, Math.sin(t) * r * radius, i % 8);
  }
  return builder.getPoints();
}

/**
 * Gaussian splats on a Fibonacci sphere, a group each of 8: flat ellipsoids (scales 3:1.2:0.4 of `size`, a little
 * larger toward the poles) turned about their own axes, opacities from 0.5 to 1, deterministic
 */
export function splatSphere(count: number, radius: number, size: number, shDegree: 0 | 1 | 2 | 3 = 0): GaussianSplats {
  const { positionGroup, splatData } = GaussianSplats.createArrays(count);
  const golden = Math.PI * (3 - Math.sqrt(5));
  for (let i = 0; i < count; ++i) {
    const y = 1 - (i / (count - 1)) * 2;
    const r = Math.sqrt(1 - y * y);
    const t = golden * i;
    positionGroup.set([Math.cos(t) * r * radius, y * radius, Math.sin(t) * r * radius, int32ToFloatBits(i % 8)], i * 4);
    const s = size * (1 + 0.5 * Math.abs(y));
    // a turn of `t` about an axis by the index (unit length: normalized by `setSplat`)
    const half = t / 2;
    const ax = Math.sin(i * 0.7);
    const ay = Math.cos(i * 1.3);
    const az = Math.sin(i * 0.4 + 1);
    const sin = Math.sin(half);
    setSplat(
      splatData,
      i,
      Math.log(3 * s),
      Math.log(1.2 * s),
      Math.log(0.4 * s),
      ax * sin,
      ay * sin,
      az * sin,
      Math.cos(half),
      0.5 + (0.5 * ((i * 7) % 11)) / 10,
    );
  }
  // view-dependent color of a fixed pattern by splat, basis function and channel
  const sh = encodeSplatSh(count, shDegree, (i, k, c) => 0.6 * Math.sin(i * 0.37 + k * 1.3 + c * 2.1));
  return GaussianSplats.create(positionGroup, splatData, count, undefined, sh);
}

/** Linear codebook of 256 entries over `[min, max]` and the byte of `v` in it */
function linearCodebook(min: number, max: number) {
  const range = max > min ? max - min : 1;
  const values = Array.from({ length: 256 }, (_, i) => min + (range * i) / 255);
  const code = (v: number) => Math.max(0, Math.min(255, Math.round(((v - min) / range) * 255)));
  return { values, code };
}

/**
 * `count` faint Gaussian splats of three channels in a ball, for splats that add light: the first long along z, the
 * others round, their amplitudes a density
 */
export function splatHaze(count: number, radius: number): GaussianSplats {
  const { positionGroup, splatData } = GaussianSplats.createArrays(count);
  const density = new Float32Array(count * 4);
  const golden = Math.PI * (3 - Math.sqrt(5));
  for (let i = 0; i < count; ++i) {
    const z = 1 - (2 * i + 1) / count;
    const r = radius * Math.cbrt(((i * 0.7548776662) % 1) + 0.02);
    const angle = golden * i;
    const across = Math.sqrt(1 - z * z);
    const channel = i % 3;
    positionGroup.set([r * across * Math.cos(angle), r * across * Math.sin(angle), r * z, int32ToFloatBits(i)], i * 4);
    const size = Math.log(radius * 0.12);
    setSplat(splatData, i, size, size, size + (channel === 0 ? 1.4 : 0), 0.3 * channel, 0.2, 0, 1, 1);
    density[i * 4 + channel] = 0.02;
  }
  return GaussianSplats.create(positionGroup, splatData, count, undefined, undefined, { density });
}

/** Version 3's exponential map of a unit rotation `x, y, z, w` (w made positive), as splat-transform writes it */
function sogExpMap(x: number, y: number, z: number, w: number) {
  if (w < 0) [x, y, z, w] = [-x, -y, -z, -w];
  const sv = Math.sqrt(x * x + y * y + z * z);
  const k = sv > 1e-12 ? Math.atan2(sv, w) / sv / (Math.PI / 2) : 1 / (Math.PI / 2);
  return [x, y, z].map((v) => Math.min(255, Math.max(0, Math.round(v * k * 127 + 128))));
}

/**
 * The splats of `splatSphere` as SOG (version 3, its images uploaded to `graphics` and read in place, the `sog`
 * encoding): base colors of the palette by index, view-dependent color of `shDegree` as a palette of 8 entries
 */
export function splatSphereSog(
  graphics: GraphicsContext,
  count: number,
  radius: number,
  size: number,
  shDegree: 0 | 1 | 2 | 3 = 0,
): GaussianSplats {
  const golden = Math.PI * (3 - Math.sqrt(5));
  const width = Math.ceil(Math.sqrt(count));
  const height = Math.ceil(count / width);
  const image = () => new Uint8Array(width * height * 4);
  const [meansLow, meansHigh, scales, quats, sh0, labels] = [image(), image(), image(), image(), image(), image()];
  const log = (x: number) => Math.sign(x) * Math.log(Math.abs(x) + 1);
  const meansMin = Vec3.create(-log(radius * 1.1), -log(radius * 1.1), -log(radius * 1.1));
  const meansMax = Vec3.negate(Vec3(), meansMin);
  const scaleCodes = linearCodebook(Math.log(0.4 * size), Math.log(3 * 1.5 * size));
  const colorCodes = linearCodebook(-2, 2);
  const shCodes = linearCodebook(-0.6, 0.6);
  const SH_C0 = 0.28209479177387814;
  for (let i = 0; i < count; ++i) {
    const y = 1 - (i / (count - 1)) * 2;
    const r = Math.sqrt(1 - y * y);
    const t = golden * i;
    const p = [Math.cos(t) * r * radius, y * radius, Math.sin(t) * r * radius];
    const o = i * 4;
    for (let c = 0; c < 3; ++c) {
      const v = Math.round(((log(p[c]) - meansMin[c]) / (meansMax[c] - meansMin[c])) * 65535);
      meansLow[o + c] = v & 0xff;
      meansHigh[o + c] = v >> 8;
    }
    const s = size * (1 + 0.5 * Math.abs(y));
    scales.set([Math.log(3 * s), Math.log(1.2 * s), Math.log(0.4 * s)].map(scaleCodes.code), o);
    const half = t / 2;
    const axis = Vec3.normalize(Vec3(), Vec3.create(Math.sin(i * 0.7), Math.cos(i * 1.3), Math.sin(i * 0.4 + 1)));
    const sin = Math.sin(half);
    quats.set(sogExpMap(axis[0] * sin, axis[1] * sin, axis[2] * sin, Math.cos(half)), o);
    const color = Color.toRgbNormalized(Palette[i % Palette.length]);
    sh0.set(
      [0, 1, 2].map((c) => colorCodes.code((color[c] - 0.5) / SH_C0)),
      o,
    );
    const opacity = 0.5 + (0.5 * ((i * 7) % 11)) / 10;
    sh0[o + 3] = Math.round(Math.sqrt(opacity) * 204);
    labels[o] = i % 8;
  }
  const coefficients = [0, 3, 8, 15][shDegree];
  const centroids = new Uint8Array(64 * Math.max(1, coefficients) * 4);
  for (let e = 0; e < 8; ++e) {
    for (let k = 0; k < coefficients; ++k) {
      for (let c = 0; c < 3; ++c) {
        centroids[(e * coefficients + k) * 4 + c] = shCodes.code(0.6 * Math.sin(e * 0.37 + k * 1.3 + c * 2.1));
      }
    }
  }
  const codebook = new Float32Array(256 * 4);
  for (let i = 0; i < 256; ++i) {
    codebook.set([scaleCodes.values[i], colorCodes.values[i], shCodes.values[i], 0], i * 4);
  }
  const upload = (array: Uint8Array, w = width, h = height) => {
    const texture = graphics.resources.texture('image-uint8', 'rgba', 'ubyte', 'nearest');
    texture.load({ array, width: w, height: h });
    return texture;
  };
  // the centers as the shaders decode them
  const meta = { means: { mins: Array.from(meansMin), maxs: Array.from(meansMax) } } as Parameters<
    typeof createSogMeansReader
  >[0];
  const position = createSogMeansReader(meta, meansLow, meansHigh);
  const positionGroup = new Float32Array(count * 4);
  for (let i = 0; i < count; ++i) {
    positionGroup.set([position(i, 0), position(i, 1), position(i, 2), int32ToFloatBits(i % 8)], i * 4);
  }
  return GaussianSplats.createSog({
    graphics,
    count,
    positionGroup,
    // the means' ranges out of the log domain: a box of 1.1 radius a side
    centersBounds: Sphere3D.create(Vec3(), 1.1 * radius * Math.sqrt(3)),
    textures: {
      meansLow: upload(meansLow),
      meansHigh: upload(meansHigh),
      scales: upload(scales),
      quats: upload(quats),
      sh0: upload(sh0),
      shLabels: shDegree > 0 ? upload(labels) : undefined,
      shCentroids: shDegree > 0 ? upload(centroids, 64 * coefficients, 1) : undefined,
    },
    meansMin,
    meansMax,
    codebook,
    version: 3,
    sh: shDegree > 0 ? { degree: shDegree, coefficients, count: 8 } : undefined,
    maxScale: Math.exp(scaleCodes.values[255]),
  });
}

export function lineCages(): Lines {
  const builder = LinesBuilder.create();
  builder.addCage(translateScale(-2, 0, 0, 1.5), DodecahedronCage(), 0);
  builder.addCage(translateScale(2, 0, 0, 2.5), BoxCage(), 1);
  builder.addFixedCountDashes(Vec3.create(-4, -3, 0), Vec3.create(4, -3, 0), 12, 2);
  return builder.getLines();
}

/** One point at `(x, y, z)` */
export function singlePoint(x: number, y: number, z: number): Points {
  const builder = PointsBuilder.create(1, 1);
  builder.add(x, y, z, 0);
  return builder.getPoints();
}

/** One line from `start` to `end` */
export function singleLine(start: Vec3, end: Vec3): Lines {
  const builder = LinesBuilder.create(1, 1);
  builder.add(start[0], start[1], start[2], end[0], end[1], end[2], 0);
  return builder.getLines();
}

/** Connected strips (`StripLinesBuilder`): a helix, a zigzag of sharp turns and a strip of a single line */
export function lineStrips(): Lines {
  const builder = StripLinesBuilder.create(64, 16);
  builder.start(0);
  for (let i = 0; i <= 24; ++i) {
    const a = (i / 24) * 4 * Math.PI;
    builder.add(-3 + Math.cos(a) * 1.5, -3 + (i / 24) * 6, Math.sin(a) * 1.5);
  }
  builder.end();
  builder.start(1);
  for (let i = 0; i <= 6; ++i) builder.add(1 + (i % 2) * 1.5, -3 + i, 0);
  builder.end();
  builder.start(2);
  builder.add(3.5, -3, 0);
  builder.add(3.5, 3, 1);
  builder.end();
  return builder.getLines();
}

export function textLabels(props: Partial<PD.Values<Text.Params>>): Text {
  const builder = TextBuilder.create(props, 4, 1);
  builder.add('Mol*', 0, 2, 0, 1, 1, 0);
  builder.add('Visual', -2, 0, 0, 1, 1, 1);
  builder.add('Test', 2, 0, 0, 1, 1, 2);
  builder.add('ÅÄÖ 123', 0, -2, 0, 1, 1, 3);
  return builder.getText();
}

/**
 * The triangles of `mesh` as a texture mesh (unindexed, positions, normals and packed groups in float textures),
 * as GPU-computed surfaces are, built on the CPU
 */
export function textureMeshFromMesh(graphics: GraphicsContext, mesh: Mesh): TextureMesh {
  const positions = mesh.vertexBuffer.ref.value;
  const normals = mesh.normalBuffer.ref.value;
  const groups = mesh.groupBuffer.ref.value;
  const indices = mesh.indexBuffer.ref.value;
  const vertexCount = mesh.triangleCount * 3;
  const width = Math.ceil(Math.sqrt(vertexCount));
  const height = Math.ceil(vertexCount / width);
  const position = new Float32Array(width * height * 4);
  const normal = new Float32Array(width * height * 4);
  const group = new Float32Array(width * height * 4);
  const rgb = [0, 0, 0];
  for (let i = 0; i < vertexCount; ++i) {
    const v = indices[i];
    for (let c = 0; c < 3; ++c) {
      position[i * 4 + c] = positions[v * 3 + c];
      normal[i * 4 + c] = normals[v * 3 + c];
    }
    packIntToRGBArray(groups[v], rgb, 0);
    for (let c = 0; c < 3; ++c) group[i * 4 + c] = rgb[c] / 255;
  }
  const texture = (array: Float32Array) => {
    const t = graphics.resources.texture('image-float32', 'rgba', 'float', 'nearest');
    t.load({ array, width, height });
    return t;
  };
  const groupCount = Math.max(...Array.from(groups)) + 1;
  return TextureMesh.create(
    vertexCount,
    groupCount,
    texture(position),
    texture(group),
    texture(normal),
    Sphere3D.clone(mesh.boundingSphere),
  );
}
