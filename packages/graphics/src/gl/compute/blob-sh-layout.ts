/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/**
 * The spherical-harmonics degree the default fit and field kernels (`blob-fit-sh`, `blob-field-fill`) are compiled
 * for: their normal equations within WebGPU's guaranteed workgroup memory (16,384 B). A higher degree, where the
 * device has the memory (`getBlobShFitLayout`), takes the kernels compiled for it (`getBlobShKernelNames`)
 */
export const BlobShFitMaxDegree = 6;
/** The largest degree of the spherical-harmonics blobs' params: the kernels compiled for a degree go up to it */
export const BlobShDegreeBound = 12;
/** Invocations of a spherical-harmonics fit's workgroup (`blob-fit-sh`) */
export const BlobShFitWorkgroupSize = 256;
/** Rows of samples whose terms a fit's workgroup holds at once */
export const BlobShFitTile = 32;

/**
 * The sizes of `blob-fit-sh`'s arrays for `maxDegree`: the terms, the Legendre values, the normal equations' triangle,
 * a thread's entries of the triangle and the right-hand side, and the workgroup memory they take (WebGPU guarantees
 * 16,384 B: degree 6 takes 14,572)
 */
export function getBlobShFitLayout(maxDegree: number, workgroupSize: number) {
  const terms = (maxDegree + 1) ** 2;
  const legendre = ((maxDegree + 1) * (maxDegree + 2)) / 2;
  const triangle = (terms * (terms + 1)) / 2;
  const perThread = Math.ceil((triangle + terms) / workgroupSize);
  // tileTerms, tileR, tri, rhs, nearestSq, nearestAtom, maxR, failed: 4 B each
  const words = BlobShFitTile * terms + BlobShFitTile + triangle + terms + 3 * workgroupSize + 1;
  return { terms, legendre, triangle, perThread, workgroupBytes: 4 * words };
}

/**
 * The names of the fit and field kernels of spherical harmonics of `degree` (-1: ellipsoids): the default ones up to
 * `BlobShFitMaxDegree`, else those compiled for the degree (their arrays sized by it), up to `BlobShDegreeBound`
 */
export function getBlobShKernelNames(degree: number) {
  return degree <= BlobShFitMaxDegree
    ? { fit: 'blob-fit-sh', fill: 'blob-field-fill' }
    : { fit: `blob-fit-sh-${degree}`, fill: `blob-field-fill-sh-${degree}` };
}
