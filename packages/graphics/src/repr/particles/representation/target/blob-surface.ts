/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { computeMarchingCubesMesh } from '@molstar/graphics/geo/util/marching-cubes/algorithm';
import { Sphere3D } from '@molstar/core/math/geometry';
import type { Structure } from '@molstar/model/model/structure';
import type { Theme } from '@molstar/graphics/theme/theme';
import { ValueCell } from '@molstar/core/util/value-cell';
import type { VisualContext } from '../../../visual.js';
import {
  DefaultBlobDensityProps,
  computeStructureBlobSurface,
  type BlobDensityProps,
  checkBlobSurfaceBoundingSphere,
  getBlobSurfaceBoundingSphere,
} from '../../../structure/visual/util/blob-surface.js';
import { getStructureTargetSizeTheme } from './structure.js';

/** The subset of representation props needed to build a blob surface target geometry. */
export interface BlobSurfaceTargetProps {
  blobSize: number;
  blobMethod: BlobDensityProps['blobMethod'];
  resolution: number;
  adjustResolution: boolean;
  blobShape: BlobDensityProps['blobShape'];
  radiusOffset: number;
  smoothness: number;
}

/**
 * The geometry for a blob surface target is a coarse surface of the target's elements, built by
 * fitting a small number of blobs to them and polygonizing their union.
 */
export async function createBlobSurfaceTargetGeometry(
  ctx: VisualContext,
  target: Structure,
  theme: Theme,
  props: BlobSurfaceTargetProps,
  existing?: Mesh,
): Promise<Mesh> {
  const { blobSize, blobMethod, resolution, adjustResolution, blobShape, radiusOffset, smoothness } = props;

  const sizeTheme = getStructureTargetSizeTheme(theme);
  const {
    transform,
    field,
    idField,
    radiusFactor,
    maxAtomRadius,
    resolution: gridResolution,
  } = await computeStructureBlobSurface(target, sizeTheme, {
    ...DefaultBlobDensityProps,
    blobSize,
    blobMethod,
    resolution,
    adjustResolution,
    blobShape,
    radiusOffset,
    smoothness,
  }).runInContext(ctx.runtime);

  const isoLevel = Math.exp(-smoothness) / radiusFactor;
  const surface = await computeMarchingCubesMesh({ isoLevel, scalarField: field, idField }, existing).runAsChild(
    ctx.runtime,
  );

  Mesh.transform(surface, transform);
  if (ctx.graphics && !ctx.graphics.capabilities.flatInterpolation) {
    Mesh.uniformTriangleGroup(surface);
    ValueCell.updateIfChanged(surface.varyingGroup, false);
  } else {
    ValueCell.updateIfChanged(surface.varyingGroup, true);
  }

  const sphere = getBlobSurfaceBoundingSphere(Sphere3D(), target.boundary.sphere, maxAtomRadius, props, gridResolution);
  surface.setBoundingSphere(sphere);
  checkBlobSurfaceBoundingSphere(surface.vertexBuffer.ref.value, surface.vertexCount, sphere);

  return surface;
}

/** Whether the blob surface geometry must be rebuilt because relevant props changed. */
export function blobSurfaceTargetGeometryPropsChanged(
  oldProps: BlobSurfaceTargetProps,
  newProps: BlobSurfaceTargetProps,
): boolean {
  return (
    newProps.blobSize !== oldProps.blobSize ||
    newProps.blobMethod.name !== oldProps.blobMethod.name ||
    (newProps.blobMethod.name === 'clustering' &&
      oldProps.blobMethod.name === 'clustering' &&
      newProps.blobMethod.params.iterations !== oldProps.blobMethod.params.iterations) ||
    (newProps.blobMethod.name === 'emeans' &&
      oldProps.blobMethod.name === 'emeans' &&
      newProps.blobMethod.params.epochs !== oldProps.blobMethod.params.epochs) ||
    newProps.resolution !== oldProps.resolution ||
    newProps.adjustResolution !== oldProps.adjustResolution ||
    newProps.blobShape.name !== oldProps.blobShape.name ||
    (newProps.blobShape.name === 'sphericalHarmonics' &&
      oldProps.blobShape.name === 'sphericalHarmonics' &&
      (newProps.blobShape.params.degree !== oldProps.blobShape.params.degree ||
        newProps.blobShape.params.regularization !== oldProps.blobShape.params.regularization)) ||
    newProps.radiusOffset !== oldProps.radiusOffset ||
    newProps.smoothness !== oldProps.smoothness
  );
}
