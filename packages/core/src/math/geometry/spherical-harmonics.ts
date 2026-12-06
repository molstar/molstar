/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Ludovic Autin <autin@scripps.edu>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 *
 * Self-contained real spherical-harmonics utilities: associated Legendre
 * polynomials, the real SH basis Y_l^m, least-squares fitting of a radial
 * function r(theta, phi) and reconstruction from the fitted coefficients.
 *
 * The math is implemented from scratch; only Mol*'s generic dense `svd`
 * (mol-math/linear-algebra/matrix) is reused for the least-squares solve.
 *
 * Coefficient/basis ordering is flat by (l, m): index(l, m) = l*l + l + m,
 * so an expansion up to degree L has (L + 1)^2 terms.
 */

import { fastAtan2, fastCos, fastSin } from '../approx.js';
import { Matrix } from '../linear-algebra/matrix/matrix.js';
import { svd } from '../linear-algebra/matrix/svd.js';

/** Number of (l, m) terms for an expansion up to (and including) degree L. */
export function shTermCount(L: number): number {
  return (L + 1) * (L + 1);
}

/** Flat index of the (l, m) term, m in [-l, l]. */
export function shIndex(l: number, m: number): number {
  return l * l + l + m;
}

/** Packed lower-triangular index for 0 <= m <= l. */
function legendreIndex(l: number, m: number): number {
  return (l * (l + 1)) / 2 + m;
}

/**
 * Associated Legendre polynomials P_l^m(x), m >= 0, computed with the standard
 * stable recurrences. Results are written into `out` indexed by `legendreIndex`.
 * `x` is expected in [-1, 1] (typically cos(theta)).
 */
export function assocLegendre(L: number, x: number, out?: Float64Array): Float64Array {
  const size = ((L + 1) * (L + 2)) / 2;
  const p = out && out.length >= size ? out : new Float64Array(size);

  // P_0^0 = 1
  p[legendreIndex(0, 0)] = 1;
  if (L === 0) return p;

  const somx2 = Math.sqrt(Math.max(0, 1 - x * x)); // sin(theta)

  // Diagonal terms P_m^m = (-1)^m (2m-1)!! (1-x^2)^(m/2)
  let pmm = 1;
  let fact = 1;
  for (let m = 1; m <= L; ++m) {
    pmm *= -fact * somx2;
    fact += 2;
    p[legendreIndex(m, m)] = pmm;
  }

  // P_{m+1}^m = x (2m+1) P_m^m
  for (let m = 0; m < L; ++m) {
    p[legendreIndex(m + 1, m)] = x * (2 * m + 1) * p[legendreIndex(m, m)];
  }

  // Upward recurrence in l:
  // (l - m) P_l^m = x (2l - 1) P_{l-1}^m - (l + m - 1) P_{l-2}^m
  for (let m = 0; m <= L; ++m) {
    for (let l = m + 2; l <= L; ++l) {
      p[legendreIndex(l, m)] =
        (x * (2 * l - 1) * p[legendreIndex(l - 1, m)] - (l + m - 1) * p[legendreIndex(l - 2, m)]) / (l - m);
    }
  }

  return p;
}

// Precomputed normalization factors K_l^m = sqrt((2l+1)/(4pi) * (l-|m|)!/(l+|m|)!)
// Indexed directly by L (a small non-negative integer) rather than a `Map`: a plain array lookup
// avoids the hashing/bucket overhead of `Map.get`, which matters here since this is looked up on
// every `realSph` call unless the caller supplies a precomputed `norm` (see below) - `realSph` is
// called once per sample point during fitting and once per grid voxel during reconstruction, i.e.
// this is one of the hottest call sites in the whole module.
const normCache: (Float64Array | undefined)[] = [];
export function getNormFactors(L: number): Float64Array {
  const cached = normCache[L];
  if (cached) return cached;

  const size = ((L + 1) * (L + 2)) / 2;
  const norm = new Float64Array(size);
  const fourPi = 4 * Math.PI;
  for (let l = 0; l <= L; ++l) {
    for (let m = 0; m <= l; ++m) {
      // (l-m)!/(l+m)! computed as a running product to avoid large factorials
      let ratio = 1;
      for (let k = l - m + 1; k <= l + m; ++k) ratio /= k;
      norm[legendreIndex(l, m)] = Math.sqrt(((2 * l + 1) / fourPi) * ratio);
    }
  }
  normCache[L] = norm;
  return norm;
}

/**
 * Evaluate the real SH basis Y_l^m(theta, phi) for all 0 <= l <= L, -l <= m <= l.
 * `cosTheta` is the cosine of the polar angle, in [-1, 1]; phi the azimuth [-pi, pi].
 * The polar angle is taken as its cosine rather than the angle itself because that is the only
 * form the associated Legendre recurrences need - callers invariably have it directly (`z / r`
 * for a direction, or a uniform table axis), so going through `acos` here and `cos` back again
 * would cost two transcendentals per call to recover a value that was already exact.
 * Results are written into `out` (length shTermCount(L)).
 *
 * Real form:
 *   m > 0:  sqrt(2) K_l^m cos(m phi) P_l^m(cos theta)
 *   m = 0:  K_l^0 P_l^0(cos theta)
 *   m < 0:  sqrt(2) K_l^|m| sin(|m| phi) P_l^|m|(cos theta)
 */
export function realSph(
  L: number,
  cosTheta: number,
  phi: number,
  out: Float64Array,
  legendreScratch: Float64Array,
  norm: Float64Array,
): Float64Array {
  const y = out && out.length >= shTermCount(L) ? out : new Float64Array(shTermCount(L));
  const p = assocLegendre(L, cosTheta, legendreScratch);
  const sqrt2 = Math.SQRT2;

  // m = 0 band: no azimuthal (phi) dependence
  for (let l = 0; l <= L; ++l) {
    y[shIndex(l, 0)] = norm[legendreIndex(l, 0)] * p[legendreIndex(l, 0)];
  }

  // cos(m phi)/sin(m phi) via the angle-addition recurrence from a single cos(phi)/sin(phi)
  // evaluation, instead of calling Math.cos/Math.sin(m * phi) directly for every (l, m) pair -
  // the original loop nested m inside l, so it recomputed the SAME cos(m phi)/sin(m phi)
  // (which does not depend on l at all) once per l >= m, i.e. up to O(L^2) redundant
  // transcendental calls. This brings it down to 2 `Math.cos`/`Math.sin` calls total plus O(L)
  // cheap multiply-adds.
  if (L > 0) {
    const cos1 = fastCos(phi),
      sin1 = fastSin(phi);
    let cm = 1,
      sm = 0; // cos(0 * phi), sin(0 * phi)
    for (let m = 1; m <= L; ++m) {
      const cmNext = cos1 * cm - sin1 * sm;
      const smNext = sin1 * cm + cos1 * sm;
      cm = cmNext;
      sm = smNext;

      for (let l = m; l <= L; ++l) {
        const k = norm[legendreIndex(l, m)] * p[legendreIndex(l, m)] * sqrt2;
        y[shIndex(l, m)] = k * cm;
        y[shIndex(l, -m)] = k * sm;
      }
    }
  }
  return y;
}

/**
 * Spherical coordinates of a point relative to a center. The polar angle is kept as its cosine
 * (`z / r`, clamped) rather than the angle: that is the form `realSph` consumes, and it is exact
 * and free here, whereas the angle would cost an `acos` only for the callee to undo it.
 */
export interface SphericalCoord {
  r: number;
  cosTheta: number;
  phi: number;
}
export function toSpherical(x: number, y: number, z: number, out?: SphericalCoord): SphericalCoord {
  const o = out ?? { r: 0, cosTheta: 1, phi: 0 };
  const r = Math.sqrt(x * x + y * y + z * z);
  o.r = r;
  o.cosTheta = r > 1e-12 ? Math.min(1, Math.max(-1, z / r)) : 1;
  o.phi = fastAtan2(y, x);
  return o;
}

export interface SphericalHarmonicFit {
  /** Fitted coefficients, length shTermCount(L). */
  coeffs: Float64Array;
  L: number;
  /** Largest observed sample radius about the center; used to clamp reconstruction overshoot. */
  rMax: number;
}

/**
 * Least-squares fit of the radial function r(theta, phi) of `points` (flat xyz
 * array) about `center` to a real spherical-harmonic expansion up to degree L.
 *
 * Builds the symmetric normal-equations system A = B^T B (size K x K,
 * K = (L+1)^2) and rhs = B^T r without materializing the full design matrix,
 * then solves via a truncated SVD pseudo-inverse for stability.
 *
 * `maxPoints` caps the number of samples used for fitting (stride subsampling)
 * to keep high-L fits affordable; reconstruction quality is unaffected.
 *
 * `regularization` adds a scale-invariant Tikhonov term to the normal-equations
 * diagonal with per-band `l(l+1)` damping (a smoothness prior). It is the main
 * defense against the ill-conditioned, exploding fits that arise from sparse or
 * clustered samples (e.g. trace-only or low-resolution clouds): high-degree bands
 * are penalized so an under-determined system relaxes toward the mean-radius
 * sphere instead of diverging. 0 disables it.
 */
export function fitSphericalHarmonics(
  points: ArrayLike<number>,
  center: ArrayLike<number>,
  L: number,
  maxPoints = 8192,
  regularization = 0,
): SphericalHarmonicFit {
  const K = shTermCount(L);
  const { A, rhs, basis, legendre: legendreScratch } = getFitTerms(L); // A: K x K, symmetric

  const cx = center[0],
    cy = center[1],
    cz = center[2];
  const pointCount = Math.floor(points.length / 3);
  const stride = Math.max(1, Math.ceil(pointCount / maxPoints));

  const sc: SphericalCoord = { r: 0, cosTheta: 1, phi: 0 };
  let rMax = 0;
  // fetched once and reused for every sample - `realSph` would otherwise redo this lookup
  // (previously a Map.get, now an array index) on every single one of the up to `maxPoints`
  // calls below, for a value that never changes within one fit
  const norm = getNormFactors(L);

  // The samples' basis values, term-major (`phi[a * n + j]`, term `a` of sample `j`), then each
  // entry of the normal matrix as one dot product over the samples: the same sums in the same
  // order as accumulating `A += basis basis^T` sample by sample (from 0, in sample order), so the
  // same bits, but the inner loop keeps its sums in registers and serves four of them per load of
  // term `a`, where the per-sample update loaded and stored an entry of `A` for every multiply-add
  // (the accumulation 1.8x, a fit 1.5x at degree 6).
  // at least one: a `maxPoints` of 0 makes the stride Infinity, and sample 0 is still taken
  const capacity = Math.max(1, Math.ceil(pointCount / stride)) || 1; // NaN for no points and maxPoints 0
  const phi = fitScratch(K * capacity);
  const rs = fitRadiusScratch(capacity);
  let n = 0;
  for (let i = 0; i < pointCount; i += stride) {
    toSpherical(points[i * 3] - cx, points[i * 3 + 1] - cy, points[i * 3 + 2] - cz, sc);
    if (sc.r <= 1e-12) continue;
    if (sc.r > rMax) rMax = sc.r;
    realSph(L, sc.cosTheta, sc.phi, basis, legendreScratch, norm);
    for (let a = 0; a < K; ++a) phi[a * capacity + n] = basis[a];
    rs[n] = sc.r;
    ++n;
  }

  // Fewer samples than terms, regularized: solved in the samples' space, by the push-through identity
  // `(Phi^T Phi + D)^-1 Phi^T = D^-1 Phi^T (Phi D^-1 Phi^T + I)^-1` (`Phi` the samples' basis, `D` the Tikhonov
  // diagonal below): an n x n solve for the K x K one, the same coefficients up to round-off (a small group's fit, a
  // few atoms against 49 terms at degree 6, is most of a blob surface's solves)
  if (regularization > 0 && n < K) {
    const coeffs = fitInSampleSpace(phi, capacity, rs, n, L, regularization);
    if (coeffs) return { coeffs, L, rMax };
  }

  const Ad = A.data;
  for (let a = 0; a < K; ++a) {
    const oa = a * capacity;
    let r = 0;
    for (let j = 0; j < n; ++j) r += phi[oa + j] * rs[j];
    rhs[a] = r;
    // four entries at a time: each load of term `a` serves four sums (each still summed in sample order)
    let b = a;
    for (; b + 3 < K; b += 4) {
      const o0 = b * capacity,
        o1 = o0 + capacity,
        o2 = o1 + capacity,
        o3 = o2 + capacity;
      let s0 = 0,
        s1 = 0,
        s2 = 0,
        s3 = 0;
      for (let j = 0; j < n; ++j) {
        const p = phi[oa + j];
        s0 += p * phi[o0 + j];
        s1 += p * phi[o1 + j];
        s2 += p * phi[o2 + j];
        s3 += p * phi[o3 + j];
      }
      Ad[a * K + b] = s0;
      Ad[a * K + b + 1] = s1;
      Ad[a * K + b + 2] = s2;
      Ad[a * K + b + 3] = s3;
    }
    for (; b < K; ++b) {
      const ob = b * capacity;
      let sum = 0;
      for (let j = 0; j < n; ++j) sum += phi[oa + j] * phi[ob + j];
      Ad[a * K + b] = sum;
    }
  }
  // mirror to full symmetric matrix
  for (let a = 0; a < K; ++a) {
    for (let b = a + 1; b < K; ++b) {
      Ad[b * K + a] = Ad[a * K + b];
    }
  }

  // scale-invariant Tikhonov regularization with per-band l(l+1) damping:
  // A[a][a] += regularization * meanDiag * (1 + l(l+1)), l = band of flat index a
  if (regularization > 0) {
    let trace = 0;
    for (let a = 0; a < K; ++a) trace += A.data[a * K + a];
    const meanDiag = trace / K;
    if (meanDiag > 0) {
      for (let a = 0; a < K; ++a) {
        const l = Math.floor(Math.sqrt(a)); // indices [l*l, (l+1)*(l+1)-1] belong to band l
        A.data[a * K + a] += regularization * meanDiag * (1 + l * (l + 1));
      }
    }
  }

  // With Tikhonov regularization the normal matrix is SPD, so solve it exactly via Cholesky -
  // several times faster than the SVD pseudo-inverse, and since the fit runs once per unit the
  // solve dominates build/update time on large multi-chain structures. Fall back to the truncated
  // SVD pseudo-inverse when unregularized (and possibly rank-deficient) or if Cholesky fails.
  if (regularization > 0) {
    const chol = choleskySolveSymmetric(A.data, K, rhs);
    if (chol) return { coeffs: chol, L, rMax };
  }

  // Solve A x = rhs via truncated SVD pseudo-inverse: x = V diag(1/w) U^T rhs
  const W = Matrix.create(1, K, Float64Array);
  const U = Matrix.create(K, K, Float64Array);
  const V = Matrix.create(K, K, Float64Array);
  svd(A, W, U, V);

  // singular-value truncation relative to the largest
  let wMax = 0;
  for (let j = 0; j < K; ++j) wMax = Math.max(wMax, W.data[j]);
  const tol = wMax * 1e-8;

  // y = U^T rhs (column j of U dotted with rhs), z = y / w
  const z = new Float64Array(K);
  for (let j = 0; j < K; ++j) {
    const w = W.data[j];
    if (w <= tol) {
      z[j] = 0;
      continue;
    }
    let y = 0;
    for (let r = 0; r < K; ++r) y += U.data[r * K + j] * rhs[r];
    z[j] = y / w;
  }
  // x = V z
  const coeffs = new Float64Array(K);
  for (let i = 0; i < K; ++i) {
    let s = 0;
    for (let j = 0; j < K; ++j) s += V.data[i * K + j] * z[j];
    coeffs[i] = s;
  }

  return { coeffs, L, rMax };
}

/**
 * `fitSphericalHarmonics`'s per-degree scratch (its normal matrix, right-hand side, basis and Legendre values), each
 * entry written before it is read: a blob surface fits thousands of groups
 */
type FitTerms = { A: Matrix<number, number>; rhs: Float64Array; basis: Float64Array; legendre: Float64Array };
const fitTerms: (FitTerms | undefined)[] = [];
function getFitTerms(L: number): FitTerms {
  let t = fitTerms[L];
  if (!t) {
    const K = shTermCount(L);
    t = fitTerms[L] = {
      A: Matrix.create(K, K, Float64Array),
      rhs: new Float64Array(K),
      basis: new Float64Array(K),
      legendre: new Float64Array(((L + 1) * (L + 2)) / 2),
    };
  }
  return t;
}

/**
 * `fitSphericalHarmonics`'s sample basis values and radii, reused across fits (a blob surface fits
 * thousands of groups) and grown when too small, kept only up to `FitScratchRetained` values: a
 * fit of 8192 samples at degree 12 needs 11 MB, which would otherwise stay allocated
 */
const FitScratchRetained = 1 << 18;
let fitPhi = new Float64Array(0);
let fitR = new Float64Array(0);
function fitScratch(size: number) {
  if (fitPhi.length >= size) return fitPhi;
  const a = new Float64Array(size);
  if (size <= FitScratchRetained) fitPhi = a;
  return a;
}
function fitRadiusScratch(size: number) {
  if (fitR.length >= size) return fitR;
  const a = new Float64Array(size);
  if (size <= FitScratchRetained) fitR = a;
  return a;
}

/**
 * Solve a symmetric positive-definite system `A x = rhs` (A row-major, K x K) by Cholesky
 * factorization. Returns `undefined` if A is not positive definite (a non-positive pivot from
 * round-off, or a rank-deficient/unregularized system), letting the caller fall back to SVD.
 *
 * For the regularized normal equations this is exact and several times faster than the SVD
 * pseudo-inverse - and the fit runs once per unit, so the solve dominates representation
 * build/update time on large multi-chain structures.
 */
/**
 * `fitSphericalHarmonics`'s regularized fit of `n` samples (fewer than its terms) in their space: `y` of
 * `(Phi D^-1 Phi^T + I) y = r`, then the coefficients `D^-1 Phi^T y`, `D` its diagonal (`regularization` times the
 * normal matrix's mean diagonal, `1 + l(l + 1)` a band). Undefined where its mean diagonal is not positive or the
 * system not positive definite: the caller's normal equations then
 */
function fitInSampleSpace(
  phi: Float64Array,
  capacity: number,
  rs: Float64Array,
  n: number,
  L: number,
  regularization: number,
): Float64Array | undefined {
  const K = shTermCount(L);
  let trace = 0;
  for (let a = 0; a < K; ++a) {
    const oa = a * capacity;
    for (let j = 0; j < n; ++j) trace += phi[oa + j] * phi[oa + j];
  }
  const meanDiag = trace / K;
  if (!(meanDiag > 0)) return;
  if (sampleGram.length < n * n) sampleGram = new Float64Array(n * n);
  const G = sampleGram;
  G.fill(0, 0, n * n);
  for (let a = 0; a < K; ++a) {
    const l = Math.floor(Math.sqrt(a));
    const inv = 1 / (regularization * meanDiag * (1 + l * (l + 1)));
    const oa = a * capacity;
    for (let i = 0; i < n; ++i) {
      const pi = phi[oa + i] * inv;
      for (let j = 0; j <= i; ++j) G[i * n + j] += pi * phi[oa + j];
    }
  }
  for (let i = 0; i < n; ++i) {
    G[i * n + i] += 1;
    for (let j = 0; j < i; ++j) G[j * n + i] = G[i * n + j];
  }
  const y = choleskySolveSymmetric(G, n, rs);
  if (!y) return;
  const coeffs = new Float64Array(K);
  for (let a = 0; a < K; ++a) {
    const l = Math.floor(Math.sqrt(a));
    const oa = a * capacity;
    let sum = 0;
    for (let j = 0; j < n; ++j) sum += phi[oa + j] * y[j];
    coeffs[a] = sum / (regularization * meanDiag * (1 + l * (l + 1)));
  }
  return coeffs;
}
let sampleGram = new Float64Array(0);

let choleskyFactor = new Float64Array(0);
function choleskySolveSymmetric(A: ArrayLike<number>, K: number, rhs: ArrayLike<number>): Float64Array | undefined {
  // lower-triangular Cholesky factor, reused (each entry at or below the diagonal written before it is read)
  if (choleskyFactor.length < K * K) choleskyFactor = new Float64Array(K * K);
  const Lm = choleskyFactor;
  for (let i = 0; i < K; ++i) {
    for (let j = 0; j <= i; ++j) {
      let sum = A[i * K + j];
      for (let k = 0; k < j; ++k) sum -= Lm[i * K + k] * Lm[j * K + k];
      if (i === j) {
        if (!(sum > 0)) return undefined; // not positive definite (also catches NaN)
        Lm[i * K + i] = Math.sqrt(sum);
      } else {
        Lm[i * K + j] = sum / Lm[j * K + j];
      }
    }
  }
  const x = new Float64Array(K);
  // forward substitution L y = rhs (y accumulated in x)
  for (let i = 0; i < K; ++i) {
    let sum = rhs[i];
    for (let k = 0; k < i; ++k) sum -= Lm[i * K + k] * x[k];
    x[i] = sum / Lm[i * K + i];
  }
  // back substitution L^T x = y
  for (let i = K - 1; i >= 0; --i) {
    let sum = x[i];
    for (let k = i + 1; k < K; ++k) sum -= Lm[k * K + i] * x[k];
    x[i] = sum / Lm[i * K + i];
  }
  return x;
}

/** Reconstruct the radius from fitted coefficients at the given direction. `norm` can be a
 * precomputed `getNormFactors(L)` result, saving a lookup when called repeatedly for the same
 * `L` (e.g. once per grid voxel while reconstructing a blob's surface). */
export function reconstructRadius(
  coeffs: ArrayLike<number>,
  L: number,
  cosTheta: number,
  phi: number,
  basisScratch: Float64Array,
  legendreScratch: Float64Array,
  norm: Float64Array,
): number {
  const K = shTermCount(L);
  const basis = realSph(L, cosTheta, phi, basisScratch, legendreScratch, norm);
  let r = 0;
  for (let i = 0; i < K; ++i) r += coeffs[i] * basis[i];
  return r;
}

/** One star-shaped lobe: a radial SH expansion about its own center. */
export interface SphericalHarmonicLobe {
  center: number[];
  coeffs: Float64Array;
  rMax: number;
}
export interface SphericalHarmonicLobesFit {
  lobes: SphericalHarmonicLobe[];
  L: number;
}

/**
 * A bilinear-interpolatable lookup table of `R(theta, phi)` over a uniform `(nTheta+1) x nPhi`
 * grid spanning `theta` in `[0, pi]` (both poles included) and `phi` in `[-pi, pi)` (wrapping).
 *
 * Rows are uniform in `theta`, NOT in `cos(theta)`, even though that would let callers (which hold
 * a direction, i.e. `z / r`) skip an `acos`: every `m != 0` band carries `sin^|m|(theta) =
 * (1 - cos^2 theta)^(|m|/2)`, which has a square-root branch point at the poles, so `R` is analytic
 * in `theta` but not smooth in `cos(theta)`. Interpolating in `cos(theta)` costs ~20x the error
 * within `|cos theta| > 0.8` at equal table size, and converges too slowly in `nTheta` to buy back.
 */
export interface RadiusLUT {
  nTheta: number;
  nPhi: number;
  values: Float64Array;
}

/**
 * A table's columns: `cos(m phi)`, `sin(m phi)` for `m` up to `L` (`ip * (L + 1) + m`), by `realSph`'s recurrence;
 * the same for every table of `L` and `nPhi`, so kept (a blob surface builds one table a blob)
 */
const lutColumns = new Map<string, { cosM: Float64Array; sinM: Float64Array }>();
function getLUTColumns(L: number, nPhi: number) {
  const key = `${L} ${nPhi}`;
  let c = lutColumns.get(key);
  if (c) return c;
  const L1 = L + 1;
  const cosM = new Float64Array(nPhi * L1),
    sinM = new Float64Array(nPhi * L1);
  for (let ip = 0; ip < nPhi; ++ip) {
    const phi = (ip / nPhi) * 2 * Math.PI - Math.PI;
    const cos1 = fastCos(phi),
      sin1 = fastSin(phi);
    let cm = 1,
      sm = 0;
    cosM[ip * L1] = 1;
    for (let m = 1; m <= L; ++m) {
      const cmNext = cos1 * cm - sin1 * sm;
      const smNext = sin1 * cm + cos1 * sm;
      cm = cmNext;
      sm = smNext;
      cosM[ip * L1 + m] = cm;
      sinM[ip * L1 + m] = sm;
    }
  }
  lutColumns.set(key, (c = { cosM, sinM }));
  return c;
}

/** A table row's scratch by `L`: its Legendre values and per-order weights, each written before it is read */
const lutTerms: ({ legendre: Float64Array; A: Float64Array; B: Float64Array } | undefined)[] = [];
function getLUTTerms(L: number) {
  let t = lutTerms[L];
  if (!t) {
    const L1 = L + 1;
    t = lutTerms[L] = {
      legendre: new Float64Array((L1 * (L + 2)) / 2),
      A: new Float64Array(L1),
      B: new Float64Array(L1),
    };
  }
  return t;
}

/**
 * Precomputes a `RadiusLUT` for the fitted radial boundary `R(theta, phi) = sum coeffs[k] *
 * Y_k(theta, phi)`.
 *
 * ALGORITHMIC MOTIVATION: evaluating `R` directly (`reconstructRadius`) costs O(L^2) per call (a
 * fresh associated-Legendre table plus O(L) trig recurrence, since both depend on the specific
 * direction). Caching a scalar or a few intermediate values does not help when `R` must be
 * evaluated at a very large number of DIFFERENT directions - which is exactly what
 * `computeBlobSurface`'s marching-cubes splat loop does, calling it once per grid voxel within a
 * blob's padded box (easily thousands to millions of directions for one blob). Building this
 * table ONCE per blob - a fixed O(nTheta * L^2 + tableSize * L) cost (separable, see below), independent of how many voxels will
 * query it - and then looking values up via `sampleRadiusLUT` (O(1): 4 array reads + a bilinear
 * blend, no trigonometry or Legendre recursion at all) changes the TOTAL complexity of
 * reconstructing one blob's surface from O(voxels * L^2) to O(nTheta * L^2 + tableSize * L + voxels), which is
 * a genuine asymptotic win whenever (as is typical) voxels >> tableSize.
 *
 * `minR`/`maxR` clamp each table entry once at build time (rather than after every lookup).
 * `out`, if given and the right size, has its `values` array reused instead of reallocating -
 * useful when rebuilding the table once per blob but the table dimensions (which only depend on
 * the shared `shDegree` prop, not on any individual blob) stay constant across all of them.
 */
export function buildRadiusLUT(
  coeffs: ArrayLike<number>,
  L: number,
  nTheta: number,
  nPhi: number,
  minR = -Infinity,
  maxR = Infinity,
  out?: RadiusLUT,
): RadiusLUT {
  const size = (nTheta + 1) * nPhi;
  const values =
    out && out.nTheta === nTheta && out.nPhi === nPhi && out.values.length === size
      ? out.values
      : new Float64Array(size);

  // Separable: R = sum_m (A_m(theta) cos(m phi) + B_m(theta) sin(m phi)), with the per-order
  // weights A_m, B_m (the coefficients folded with the normalised Legendre values) once per row,
  // O(L^2), and each entry a sum over m, O(L); `realSph` per entry is O(L^2), the Legendre values
  // recomputed for every phi. cos(m phi), sin(m phi) per column, by `realSph`'s recurrence.
  const L1 = L + 1;
  const { cosM, sinM } = getLUTColumns(L, nPhi);
  const { legendre: legendreScratch, A, B } = getLUTTerms(L);
  const norm = getNormFactors(L);
  const sqrt2 = Math.SQRT2;

  for (let it = 0; it <= nTheta; ++it) {
    // exact `Math.cos` rather than `fastCos`: this is once per table row, not per lookup
    const cosTheta = Math.cos((it / nTheta) * Math.PI);
    const p = assocLegendre(L, cosTheta, legendreScratch);
    let a0 = 0;
    for (let l = 0; l <= L; ++l) a0 += coeffs[shIndex(l, 0)] * norm[legendreIndex(l, 0)] * p[legendreIndex(l, 0)];
    A[0] = a0;
    for (let m = 1; m <= L; ++m) {
      let am = 0,
        bm = 0;
      for (let l = m; l <= L; ++l) {
        const k = norm[legendreIndex(l, m)] * p[legendreIndex(l, m)] * sqrt2;
        am += coeffs[shIndex(l, m)] * k;
        bm += coeffs[shIndex(l, -m)] * k;
      }
      A[m] = am;
      B[m] = bm;
    }

    for (let ip = 0; ip < nPhi; ++ip) {
      const o = ip * L1;
      let r = A[0];
      for (let m = 1; m <= L; ++m) r += A[m] * cosM[o + m] + B[m] * sinM[o + m];
      if (r < minR) r = minR;
      else if (r > maxR) r = maxR;
      values[it * nPhi + ip] = r;
    }
  }
  return { nTheta, nPhi, values };
}

/**
 * Bilinearly samples a `RadiusLUT` (built by `buildRadiusLUT`) at the given direction - O(1): 4
 * array reads plus a bilinear blend, no trigonometry or Legendre recursion.
 */
export function sampleRadiusLUT(lut: RadiusLUT, theta: number, phi: number): number {
  const { nTheta, nPhi, values } = lut;

  let tt = (theta / Math.PI) * nTheta;
  if (tt < 0) tt = 0;
  else if (tt > nTheta) tt = nTheta;
  let it0 = Math.floor(tt);
  if (it0 >= nTheta) it0 = nTheta - 1;
  const it1 = it0 + 1;
  const ft = tt - it0;

  // phi wraps around the full circle: no separate last column is stored for phi = pi, it is
  // the same direction as phi = -pi (column 0), so ip1 wraps back to 0 past the last column
  let pp = ((phi + Math.PI) / (2 * Math.PI)) * nPhi;
  if (pp < 0) pp = 0;
  else if (pp >= nPhi) pp -= nPhi;
  let ip0 = Math.floor(pp);
  if (ip0 >= nPhi) ip0 = nPhi - 1;
  const fp = pp - ip0;
  let ip1 = ip0 + 1;
  if (ip1 >= nPhi) ip1 -= nPhi;

  const row0 = it0 * nPhi,
    row1 = it1 * nPhi;
  const v00 = values[row0 + ip0],
    v01 = values[row0 + ip1];
  const v10 = values[row1 + ip0],
    v11 = values[row1 + ip1];

  const v0 = v00 + (v01 - v00) * fp;
  const v1 = v10 + (v11 - v10) * fp;
  return v0 + (v1 - v0) * ft;
}
