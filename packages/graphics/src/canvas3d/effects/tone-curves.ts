/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The output step's tone curves on the CPU, as its programs compute them (`tone-mapping.frag.ts`, `.wgsl.ts`): for the
// exposure at which an operator keeps middle grey where it was, by its white (`white` rolls off the
// light above white without darkening the mid-tones)

import { saturate } from '@molstar/core/math/interpolate';
import { Mat3 } from '@molstar/core/math/linear-algebra/3d/mat3';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import type { ToneMappingOperator } from './params.js';

type V3 = [number, number, number];

/** a 3x3 matrix by its columns, as GLSL's `mat3(c0, c1, c2)` (column-major, as `Mat3`) */
const m3 = (columns: readonly V3[]) => Mat3.fromArray(Mat3(), columns.flat(), 0);

/** `m` times `v`, as the programs' `m * v` */
const mul = (m: Mat3, v: V3): V3 => Array.from(Vec3.transformMat3(Vec3(), v as unknown as Vec3, m)) as V3;

const SrgbToRec2020 = m3([
  [0.6274, 0.0691, 0.0164],
  [0.3293, 0.9195, 0.088],
  [0.0433, 0.0113, 0.8956],
]);
const Rec2020ToSrgb = m3([
  [1.6605, -0.1246, -0.0182],
  [-0.5876, 1.1329, -0.1006],
  [-0.0728, -0.0083, 1.1187],
]);
const AgxInset = m3([
  [0.856627153315983, 0.137318972929847, 0.11189821299995],
  [0.0951212405381588, 0.761241990602591, 0.0767994186031903],
  [0.0482516061458583, 0.101439036467562, 0.811302368396859],
]);
const AgxOutset = m3([
  [1.1271005818144368, -0.1413297634984383, -0.14132976349843826],
  [-0.11060664309660323, 1.157823702216272, -0.11060664309660294],
  [-0.016493938717834573, -0.016493938717834257, 1.2519364065950405],
]);

function agx(c: V3): V3 {
  let v = mul(AgxInset, mul(SrgbToRec2020, c));
  v = v.map((x) => saturate((Math.log2(Math.max(x, 1e-10)) + 12.47393) / 16.49999)) as V3;
  v = v.map((x) => {
    const x2 = x * x;
    const x4 = x2 * x2;
    return 15.5 * x4 * x2 - 40.14 * x4 * x + 31.96 * x4 - 6.868 * x2 * x + 0.4298 * x2 + 0.1191 * x - 0.00232;
  }) as V3;
  v = mul(AgxOutset, v).map((x) => Math.max(x, 0) ** 2.2) as V3;
  return mul(Rec2020ToSrgb, v).map(saturate) as V3;
}

const AcesInput = m3([
  [0.59719, 0.076, 0.0284],
  [0.35458, 0.90834, 0.13383],
  [0.04823, 0.01566, 0.83777],
]);
const AcesOutput = m3([
  [1.60475, -0.10208, -0.00327],
  [-0.53108, 1.10813, -0.07276],
  [-0.07367, -0.00605, 1.07602],
]);

function aces(c: V3): V3 {
  const v = mul(AcesInput, c.map((x) => x / 0.6) as V3).map(
    (x) => (x * (x + 0.0245786) - 0.000090537) / (x * (0.983729 * x + 0.432951) + 0.238081),
  ) as V3;
  return mul(AcesOutput, v).map(saturate) as V3;
}

function neutral(c: V3): V3 {
  const x = Math.min(c[0], c[1], c[2]);
  const offset = x < 0.08 ? x - 6.25 * x * x : 0.04;
  let v = c.map((y) => y - offset) as V3;
  const peak = Math.max(v[0], v[1], v[2]);
  if (peak < 0.76) return v;
  const d = 0.24;
  const newPeak = 1 - (d * d) / (peak + d - 0.76);
  v = v.map((y) => (y * newPeak) / peak) as V3;
  const g = 1 - 1 / (0.15 * (peak - newPeak) + 1);
  return v.map((y) => y + (newPeak - y) * g) as V3;
}

/**
 * Extended Reinhard on luminance (Reinhard et al. 2002, eq. 4): the luminance `L` (Rec. 709) to
 * `L (1 + L / white^2) / (1 + L)`, `white` to 1, the colour scaled with it (the hue kept, a channel may pass 1: clipped
 * by the programs); at `white` 1 the identity
 */
export function reinhard(c: V3, white: number): V3 {
  const l = 0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2];
  if (l <= 0) return c;
  const scale = (1 + l / (white * white)) / (1 + l);
  return c.map((y) => y * scale) as V3;
}

const Curves: { [O in ToneMappingOperator]: (c: V3, white: number) => V3 } = { agx, aces, neutral, reinhard };

/** the curve of `operator` on grey `x` (linear), divided by it at `white` (as the programs: white kept white) */
function mapGrey(operator: ToneMappingOperator, x: number, white: number) {
  const curve = Curves[operator];
  return curve([x, x, x], white)[1] / Math.max(curve([white, white, white], white)[1], 1e-4);
}

const MiddleGrey = 0.18;
const cache = new Map<string, number>();

/**
 * The exposure, in stops, at which `operator` keeps middle grey (0.18 linear) where it was, its curve divided by the
 * curve at the scaled `white`: the exposure setting relative to it, so 0 is the image's brightness with the operator's
 * contrast and colour at any white, and a higher white rolls off more of the light above white without darkening the
 * mid-tones. By bisection over the curve (monotonic in the exposure where it is not clipped), cached
 */
export function getToneMappingGreyExposure(operator: ToneMappingOperator, white = 1): number {
  const key = `${operator}:${white}`;
  const cached = cache.get(key);
  if (cached !== undefined) return cached;
  // the grey mapped at 2^e: rises with e (the grey nearer the curve's shoulder relative to the white)
  const mapped = (e: number) => mapGrey(operator, MiddleGrey * 2 ** e, white * 2 ** e);
  let lo = -8;
  let hi = 8;
  for (let i = 0; i < 60; ++i) {
    const mid = 0.5 * (lo + hi);
    if (mapped(mid) < MiddleGrey) lo = mid;
    else hi = mid;
  }
  const exposure = 0.5 * (lo + hi);
  cache.set(key, exposure);
  return exposure;
}
