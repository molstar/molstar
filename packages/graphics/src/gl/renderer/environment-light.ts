/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Scheduler } from '@molstar/core/task';
import { now } from '@molstar/core/util/now';
import type { ColorSpace } from '../renderer.js';

/**
 * Light from a room around the scene (`_spec/environment.md`), one of the two here or of images (`environment-image`):
 * what a surface gets of it by its normal (`EnvironmentLight.diffuse`) and what it mirrors by its roughness
 * (`EnvironmentLight.levels`). Plain code, the same for every backend.
 */

/**
 * The light from a direction (a unit vector: x right, y up, z to the viewer) into `out`, in linear light; its scale is
 * free, the mean is taken out (`getEnvironmentLight`)
 */
export type EnvironmentSource = (out: Float64Array, x: number, y: number, z: number) => void;

function smoothstep(a: number, b: number, x: number) {
  const t = Math.min(Math.max((x - a) / (b - a), 0), 1);
  return t * t * (3 - 2 * t);
}

/**
 * A rectangular lamp around `direction`, `width` and `height` the tangents of its half extents, `soft` those of how far
 * its edge fades to either side
 */
function softbox(direction: [number, number, number], width: number, height: number, strength: number, soft: number) {
  const l = Math.hypot(...direction);
  const [nx, ny, nz] = [direction[0] / l, direction[1] / l, direction[2] / l];
  // across: level, up x n
  const r = Math.hypot(nz, nx);
  const [rx, rz] = [nz / r, -nx / r];
  const [ux, uy, uz] = [ny * rz, nz * rx - nx * rz, -ny * rx];
  return (x: number, y: number, z: number) => {
    const d = x * nx + y * ny + z * nz;
    if (d <= 0) return 0;
    const a = Math.abs(x * rx + z * rz) / d;
    if (a >= width + soft) return 0;
    const b = Math.abs(x * ux + y * uy + z * uz) / d;
    if (b >= height + soft) return 0;
    return (
      strength * (1 - smoothstep(width - soft, width + soft, a)) * (1 - smoothstep(height - soft, height + soft, b))
    );
  };
}

/**
 * The lamps of `studio`: the large one where the key light is by default, a tall one right, two behind, one above. None
 * has a hard edge: metal shows it as a corner in every highlight
 */
const Softboxes = [
  softbox([-0.75, 0.75, 0.75], 0.75, 0.65, 3.2, 0.6),
  softbox([1, 0.15, 0.35], 0.3, 0.9, 1.8, 0.2),
  softbox([-0.9, 0.2, -0.8], 0.18, 0.9, 2.4, 0.15),
  softbox([0.7, 0.5, -0.9], 0.22, 0.7, 2.4, 0.15),
  softbox([0, 1, -0.05], 0.8, 0.5, 1.4, 0.3),
];

export const EnvironmentSources = {
  /** a photographer's room: gray, so that no color shifts */
  studio: (out, x, y, z) => {
    let v = 0.18 + 0.22 * smoothstep(-0.6, 0.9, y);
    for (const lamp of Softboxes) v += lamp(x, y, z);
    out[0] = out[1] = out[2] = v;
  },
  /** a blue sky over brown ground, in haze between them: metal shows a horizon as a line across every atom */
  sky: (out, _x, y, _z) => {
    const t = smoothstep(-0.6, 0.6, y);
    const up = smoothstep(-0.2, 1, y);
    out[0] = 0.32 + (1.15 - 0.85 * up - 0.32) * t;
    out[1] = 0.27 + (1.2 - 0.65 * up - 0.27) * t;
    out[2] = 0.22 + (1.3 - 0.3 * up - 0.22) * t;
  },
} satisfies { [k: string]: EnvironmentSource };
export type EnvironmentSourceName = keyof typeof EnvironmentSources;

//

/** Texels a side of a face of the mirrored image's finest level */
export const EnvironmentSize = 128;
/**
 * The level mirrored at roughness 1 (`EnvironmentRoughLevel` in the shaders), roughness `level / this` at the others.
 * The levels go on to one texel, as WebGL1 wants them, at roughness 1 as well
 */
export const EnvironmentRoughLevel = 5;
/**
 * How much rougher a surface mirrors for how much its normal changes over a pixel: 12 levels of 255 changed on small
 * metal atoms by a small turn without it, 10 with it, 7 in a picture of 25 samples a pixel (at 1 9, but blurred)
 */
export const NormalChangeRoughness = 0.7;
const LevelCount = 8;
/** Samples a texel of each level takes (their error: at most 0.05 of the mean); the finest is the image itself */
const Samples = [0, 64, 128, 256, 1024, 2048, 2048, 2048];

export type EnvironmentLight = {
  /**
   * What a surface gets over pi by its normal, of a mean of 1: nine colors, the factors of 1, y, z, x, xy, yz, 3zz - 1,
   * xz and xx - yy (spherical harmonics, the cosine lobe in them)
   */
  readonly diffuse: Float32Array;
  /**
   * What it mirrors, by roughness: the levels of a cube texture, each its six faces one after the other (+x, -x, +y, -y,
   * +z, -z; rows top to bottom), `rgba`
   */
  readonly levels: readonly Float32Array[];
};

/** The direction to the center of a texel of face `f`, `s` and `t` from -1 to 1 (right and down), not of unit length */
function setFaceDirection(out: Float64Array, f: number, s: number, t: number) {
  out[0] = f === 0 ? 1 : f === 1 ? -1 : f === 5 ? -s : s;
  out[1] = f === 2 ? 1 : f === 3 ? -1 : -t;
  out[2] = f === 0 ? -s : f === 1 ? s : f === 2 ? t : f === 3 ? -t : f === 4 ? 1 : -1;
}

/**
 * Calls `f` with the unit direction to each texel's center of a cube of `size` texels a side, and the texel's index; of
 * its rows, those of the six faces one after the other, `from` to `to`
 */
export function forEachTexel(
  size: number,
  f: (x: number, y: number, z: number, i: number, length: number) => void,
  from = 0,
  to = 6 * size,
) {
  const d = new Float64Array(3);
  for (let row = from; row < to; ++row) {
    const face = Math.floor(row / size);
    const t = (2 * (row - face * size) + 1) / size - 1;
    for (let x = 0; x < size; ++x) {
      setFaceDirection(d, face, (2 * x + 1) / size - 1, t);
      // (not `Math.hypot`: several times as slow)
      const l = Math.sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
      f(d[0] / l, d[1] / l, d[2] / l, row * size + x, l);
    }
  }
}

/** The basis of `EnvironmentLight.diffuse` at a unit direction */
function setBasis(out: Float64Array, x: number, y: number, z: number) {
  out[0] = 1;
  out[1] = y;
  out[2] = z;
  out[3] = x;
  out[4] = x * y;
  out[5] = y * z;
  out[6] = 3 * z * z - 1;
  out[7] = x * z;
  out[8] = x * x - y * y;
}
/** What the projection onto each of the basis is scaled by: one over the mean of its square over the sphere */
const BasisScale = [1, 3, 3, 3, 15, 15, 5 / 4, 15, 15 / 4];
/** What the cosine lobe leaves of each band */
const CosineScale = [1, 2 / 3, 2 / 3, 2 / 3, 1 / 4, 1 / 4, 1 / 4, 1 / 4, 1 / 4];

/**
 * The nine colors whose sum over the basis is the closest to `source` (least squares over the sphere), which is given
 * the texel's index as well
 */
function project(source: (out: Float64Array, x: number, y: number, z: number, i: number) => void, size: number) {
  const out = new Float64Array(27);
  const basis = new Float64Array(9);
  const c = new Float64Array(3);
  let sum = 0;
  forEachTexel(size, (x, y, z, i, length) => {
    const w = 1 / length ** 3; // the solid angle of a texel
    sum += w;
    source(c, x, y, z, i);
    setBasis(basis, x, y, z);
    for (let k = 0; k < 9; ++k) {
      for (let j = 0; j < 3; ++j) out[k * 3 + j] += w * basis[k] * BasisScale[k] * c[j];
    }
  });
  for (let k = 0; k < 27; ++k) out[k] /= sum;
  return out;
}

/**
 * Work done a slice at a time (some milliseconds each), for who does it to give way between them: it yields nothing,
 * and returns the result
 */
export type Slices<T> = Generator<void, T, void>;

/** What work done between frames may take at once, in ms, before frames and input get their turn */
export const MaxTaskTime = 8;

/** All of `work`, giving way after each `MaxTaskTime`; nothing once it `isDropped` */
export async function finishBetweenFrames<T>(
  work: Slices<T>,
  isDropped: () => boolean = () => false,
): Promise<T | undefined> {
  let start = -Infinity;
  while (!isDropped()) {
    if (now() - start > MaxTaskTime) {
      await Scheduler.immediatePromise();
      start = now();
      continue;
    }
    const { done, value } = work.next();
    if (done) return value;
  }
  return undefined;
}

/** The image of `source`, of `EnvironmentSize` texels a side: its six faces as `EnvironmentLight.levels` has them */
function* createImage(source: EnvironmentSource): Slices<Float32Array> {
  const out = new Float32Array(EnvironmentSize * EnvironmentSize * 6 * 4);
  const c = new Float64Array(3);
  const setTexel = (x: number, y: number, z: number, i: number) => {
    source(c, x, y, z);
    for (let j = 0; j < 3; ++j) out[i * 4 + j] = c[j];
  };
  for (let face = 0; face < 6; ++face) {
    forEachTexel(EnvironmentSize, setTexel, face * EnvironmentSize, (face + 1) * EnvironmentSize);
    yield;
  }
  return out;
}

/** `image` of `size` texels a side at half of it, each texel the mean of four */
function halve(image: Float32Array, size: number) {
  const s = size / 2;
  const out = new Float32Array(s * s * 6 * 4);
  for (let face = 0, o = 0; face < 6; ++face) {
    for (let y = 0; y < s; ++y) {
      for (let x = 0; x < s; ++x) {
        const a = ((face * size + 2 * y) * size + 2 * x) * 4;
        const b = a + size * 4;
        for (let j = 0; j < 4; ++j, ++o)
          out[o] = (image[a + j] + image[a + j + 4] + image[b + j] + image[b + j + 4]) / 4;
      }
    }
  }
  return out;
}

/**
 * The directions a surface of `roughness` mirrors, looked at along its normal (GGX, by importance): each its x, y, z
 * about the normal, its weight (the cosine) and the level of the image it stands for a texel of
 */
function createLobe(roughness: number, count: number) {
  const a2 = roughness ** 4;
  const out: number[] = [];
  for (let i = 0; i < count; ++i) {
    // Hammersley's points
    let v = 0;
    for (let k = i, f = 0.5; k > 0; k >>= 1, f /= 2) v += (k & 1) * f;
    const u = (i + 0.5) / count;
    const c = Math.sqrt((1 - u) / (1 + (a2 - 1) * u));
    const s = Math.sqrt(1 - c * c);
    const z = 2 * c * c - 1;
    if (z <= 0) continue;
    // the solid angle a sample stands for against a texel's; a level finer, as a texel is read where it is hit
    const density = a2 / (Math.PI * (c * c * (a2 - 1) + 1) ** 2) / 4;
    const texel = (4 * Math.PI) / (6 * EnvironmentSize * EnvironmentSize);
    const level = 0.5 * Math.log2(1 / (count * density) / texel);
    const phi = 2 * Math.PI * v;
    out.push(
      2 * c * s * Math.cos(phi),
      2 * c * s * Math.sin(phi),
      z,
      z,
      Math.min(Math.max(Math.round(level - 1.5), 0), 5),
    );
  }
  return out;
}

/**
 * The brightest texels of an image, what of them is above the others: each the unit direction to it and its light
 * (`rgb`, times its solid angle)
 */
type Lamps = readonly number[];

/** Lamps at most, and how many times the mean a texel in them is at least */
const MaxLampCount = 2048;
const MinLampLight = 8;

/**
 * Takes the lamps out of `image` (of a mean of 1), its brightest texels darkened to `MinLampLight`. Why: the filter
 * samples, and a sun of a texel or two, with half of all light in it, is either missed or hit far too hard, a larger one
 * unevenly by the texels around it. Of too many, those side by side are one: so large a lamp is smooth by them too
 */
function takeLamps(image: Float32Array): { rest: Float32Array; lamps: Lamps } {
  const getLight = (i: number) => Math.max(image[i * 4], image[i * 4 + 1], image[i * 4 + 2]);
  let count = 0;
  for (let i = 0; i < image.length / 4; ++i) if (getLight(i) > MinLampLight) ++count;
  if (!count) return { rest: image, lamps: [] };
  let block = 1;
  while (count > MaxLampCount * block * block) block *= 2;
  const rest = Float32Array.from(image);
  const byBlock = new Map<number, number[]>();
  forEachTexel(EnvironmentSize, (x, y, z, i, length) => {
    const light = getLight(i);
    if (light <= MinLampLight) return;
    const column = i % EnvironmentSize;
    const row = (i - column) / EnvironmentSize;
    const key = Math.floor(row / block) * EnvironmentSize + Math.floor(column / block);
    let lamp = byBlock.get(key);
    if (!lamp) byBlock.set(key, (lamp = [0, 0, 0, 0, 0, 0]));
    const solidAngle = (2 / EnvironmentSize) ** 2 / length ** 3;
    for (let j = 0; j < 3; ++j) {
      rest[i * 4 + j] *= MinLampLight / light;
      const taken = (image[i * 4 + j] - rest[i * 4 + j]) * solidAngle;
      lamp[3 + j] += taken;
      lamp[0] += x * taken;
      lamp[1] += y * taken;
      lamp[2] += z * taken;
    }
  });
  const lamps: number[] = [];
  for (const [x, y, z, ...light] of byBlock.values()) {
    const length = Math.hypot(x, y, z);
    lamps.push(x / length, y / length, z / length, ...light);
  }
  return { rest, lamps };
}

/** Samples a slice of the filter takes */
const SliceSamples = 1 << 18;

/** The mirrored image at `roughness`, `size` texels a side, from the levels of the image itself and its `lamps` */
function* filterLevel(
  image: readonly Float32Array[],
  lamps: Lamps,
  size: number,
  roughness: number,
  count: number,
): Slices<Float32Array> {
  const out = new Float32Array(size * size * 6 * 4);
  const lobe = createLobe(roughness, count);
  // the lobe of the samples as a function of the cosine to its middle, `c / (b + k c)^2`, and that all around
  const a2 = roughness ** 4;
  const k2 = (a2 - 1) / 2;
  const b2 = (a2 + 1) / 2;
  const all = 2 * Math.PI * (k2 ? (Math.log(a2 / b2) + b2 / a2 - 1) / k2 ** 2 : 0.5);
  const filterTexel = (nx: number, ny: number, nz: number, i: number) => {
    // a frame about the normal
    const upright = Math.abs(ny) < 0.9;
    const l = upright ? Math.hypot(nz, nx) : Math.hypot(ny, nz);
    const tx = upright ? nz / l : 0;
    const ty = upright ? 0 : -nz / l;
    const tz = upright ? -nx / l : ny / l;
    const bx = ny * tz - nz * ty;
    const by = nz * tx - nx * tz;
    const bz = nx * ty - ny * tx;
    let r = 0;
    let g = 0;
    let b = 0;
    let sum = 0;
    for (let k = 0, kl = lobe.length; k < kl; k += 5) {
      const lx = lobe[k];
      const ly = lobe[k + 1];
      const lz = lobe[k + 2];
      const x = tx * lx + bx * ly + nx * lz;
      const y = ty * lx + by * ly + ny * lz;
      const z = tz * lx + bz * ly + nz * lz;
      // the texel there (`setFaceDirection`'s inverse)
      const ax = Math.abs(x);
      const ay = Math.abs(y);
      const az = Math.abs(z);
      let face: number;
      let s: number;
      let t: number;
      if (ax >= ay && ax >= az) {
        face = x > 0 ? 0 : 1;
        s = -z / x;
        t = -y / ax;
      } else if (ay >= az) {
        face = y > 0 ? 2 : 3;
        s = x / ay;
        t = z / y;
      } else {
        face = z > 0 ? 4 : 5;
        s = x / z;
        t = -y / az;
      }
      const level = lobe[k + 4];
      const n = EnvironmentSize >> level;
      const u = Math.min(((s + 1) * 0.5 * n) | 0, n - 1);
      const v = Math.min(((t + 1) * 0.5 * n) | 0, n - 1);
      const o = ((face * n + v) * n + u) * 4;
      const texels = image[level];
      const w = lobe[k + 3];
      r += texels[o] * w;
      g += texels[o + 1] * w;
      b += texels[o + 2] * w;
      sum += w;
    }
    r /= sum;
    g /= sum;
    b /= sum;
    for (let k = 0, kl = lamps.length; k < kl; k += 6) {
      const c = nx * lamps[k] + ny * lamps[k + 1] + nz * lamps[k + 2];
      if (c <= 0) continue;
      const w = c / ((b2 + k2 * c) ** 2 * all);
      r += lamps[k + 3] * w;
      g += lamps[k + 4] * w;
      b += lamps[k + 5] * w;
    }
    out[i * 4] = r;
    out[i * 4 + 1] = g;
    out[i * 4 + 2] = b;
    out[i * 4 + 3] = 1;
  };
  const rows = Math.max(Math.floor(SliceSamples / (size * (count + lamps.length / 6))), 1);
  for (let row = 0; row < 6 * size; row += rows) {
    forEachTexel(size, filterTexel, row, Math.min(row + rows, 6 * size));
    yield;
  }
  return out;
}

/**
 * The light of `image` (`rgba` of six faces of `EnvironmentSize` texels a side, as `EnvironmentLight.levels` has them) in
 * linear light, its mean (over directions and colors) 1. Takes the image: it is the finest level
 */
export function* filterLight(image: Float32Array): Slices<EnvironmentLight> {
  const diffuse = project((c, _x, _y, _z, i) => {
    for (let j = 0; j < 3; ++j) c[j] = image[i * 4 + j];
  }, EnvironmentSize);
  const mean = (diffuse[0] + diffuse[1] + diffuse[2]) / 3;
  if (!(mean > 0 && mean < Infinity)) throw new Error('an image without light');
  for (let k = 0; k < 9; ++k) {
    for (let j = 0; j < 3; ++j) diffuse[k * 3 + j] *= CosineScale[k] / mean;
  }
  for (let i = 0; i < image.length; ++i) image[i] = i % 4 === 3 ? 1 : image[i] / mean;
  yield;
  const { rest, lamps } = takeLamps(image);
  yield;
  const halves = [rest];
  for (let s = EnvironmentSize; s > 4; s /= 2) halves.push(halve(halves[halves.length - 1], s));
  const levels = [image];
  for (let l = 1; l < LevelCount; ++l) {
    const roughness = Math.min(l / EnvironmentRoughLevel, 1);
    levels.push(yield* filterLevel(halves, lamps, EnvironmentSize >> l, roughness, Samples[l]));
  }
  return { diffuse: Float32Array.from(diffuse), levels };
}

/** The same light from everywhere, of a mean of 1, as what an ambient light without a room is: mirrored, a texel a face */
export const EvenLight: EnvironmentLight = {
  diffuse: new Float32Array(27).fill(1, 0, 3),
  levels: [new Float32Array(6 * 4).fill(1)],
};

/** What a surface gets of `light` over pi by its normal */
export function getDiffuseLight(out: Float64Array, light: EnvironmentLight, x: number, y: number, z: number) {
  const basis = new Float64Array(9);
  setBasis(basis, x, y, z);
  out.fill(0, 0, 3);
  for (let k = 0; k < 9; ++k) {
    for (let j = 0; j < 3; ++j) out[j] += light.diffuse[k * 3 + j] * basis[k];
  }
  return out;
}

/** The exponent light is encoded with where colors are lit in display values, as `getLightIntensities` has it */
const DisplayExponent = 1 / 2.2;

/** `light`'s colors as gray as `saturation` says, 0 for all, 1 as they are */
function saturate(light: EnvironmentLight, saturation: number): EnvironmentLight {
  const apply = (a: Float32Array, stride: number) => {
    const out = Float32Array.from(a);
    for (let i = 0; i < a.length; i += stride) {
      const gray = (a[i] + a[i + 1] + a[i + 2]) / 3;
      for (let j = 0; j < 3; ++j) out[i + j] = gray + (a[i + j] - gray) * saturation;
    }
    return out;
  };
  return { diffuse: apply(light.diffuse, 3), levels: light.levels.map((l) => apply(l, 4)) };
}

/**
 * `light` for colors lit in display values: filtered as light, then encoded, the mean of what surfaces get 1 again. The
 * nine numbers are those closest to the encoded light
 */
function toDisplay(light: EnvironmentLight): EnvironmentLight {
  const encoded: EnvironmentSource = (out, x, y, z) => {
    getDiffuseLight(out, light, x, y, z);
    for (let j = 0; j < 3; ++j) out[j] = Math.max(out[j], 0) ** DisplayExponent;
  };
  const diffuse = project(encoded, 16);
  const mean = (diffuse[0] + diffuse[1] + diffuse[2]) / 3;
  return {
    diffuse: Float32Array.from(diffuse, (v) => v / mean),
    levels: light.levels.map((l) => {
      const out = new Float32Array(l.length);
      for (let i = 0; i < l.length; ++i) out[i] = i % 4 === 3 ? 1 : l[i] ** DisplayExponent / mean;
      return out;
    }),
  };
}

/** The rooms in linear light, once made (two megabytes each), or as they are made (about 50 ms) */
const roomLights = new Map<EnvironmentSourceName, EnvironmentLight | Promise<EnvironmentLight>>();

/** The light of a room as filtered (`filterLight`): there from its second use on, first made between frames */
export function getRoomLight(name: EnvironmentSourceName): EnvironmentLight | Promise<EnvironmentLight> {
  let light = roomLights.get(name);
  if (!light) {
    const make = async () => {
      const made = (await finishBetweenFrames(createRoomLight(name)))!;
      roomLights.set(name, made);
      return made;
    };
    roomLights.set(name, (light = make()));
  }
  return light;
}

/** That of `getRoomLight` */
export function* createRoomLight(name: EnvironmentSourceName): Slices<EnvironmentLight> {
  return yield* filterLight(yield* createImage(EnvironmentSources[name]));
}

/** `light`, as filtered (`filterLight`), for colors lit in `colorSpace` (some milliseconds) */
export function getEnvironmentLight(
  light: EnvironmentLight,
  saturation: number,
  colorSpace: ColorSpace,
): EnvironmentLight {
  if (saturation !== 1) light = saturate(light, saturation);
  return colorSpace === 'linear' ? light : toDisplay(light);
}
