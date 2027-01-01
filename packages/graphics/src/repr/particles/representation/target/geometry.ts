/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import { ValueCell } from '@molstar/core/util/value-cell';
import { ParticleTarget } from '@molstar/model/model/particles/particle-list';
import type { Theme } from '@molstar/graphics/theme/theme';
import { type VisualContext } from '../../../visual.js';
import { BlobSurfaceGpuLimitError } from '../../../structure/visual/util/blob-surface-gpu.js';
import { applySurfaceLevel } from '../../../structure/visual/util/surface-levels.js';
import {
  createTargetOctahedron,
  createTargetOctahedronTextureMesh,
  capTargetSurfaceLevel,
  dropTargetFarLevel,
  getTargetFarStart,
  setFarLevels,
  setTargetFarLevels,
} from './surface-levels.js';
import { getSitesSurfacePoints, getStructureSurfacePoints, type SurfacePoints } from './surface-points.js';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { Geometry } from '@molstar/graphics/geo/geometry/geometry';
import type { LodLevelsValue } from '@molstar/graphics/gl/renderable';
import { Tubes } from '@molstar/graphics/geo/geometry/tubes/tubes';
import {
  type CartoonTargetProps,
  cartoonTargetGeometryPropsChanged,
  createCartoonTarget,
  getCartoonMeshStarts,
  getCartoonTargetChoice,
  getCartoonTargetFinest,
  isCartoonTargetGeometry,
} from './cartoon.js';
import { Spheres } from '@molstar/graphics/geo/geometry/spheres/spheres';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { TextureMesh } from '@molstar/graphics/geo/geometry/texture-mesh/texture-mesh';
import { type Box3D } from '@molstar/core/math/geometry';
import {
  createStructureTargetGeometry,
  type StructureTargetProps,
  structureTargetGeometryPropsChanged,
  structureTargetMustRecreate,
  structureTargetSizeFactorChanged,
  structureTargetUseImpostor,
} from './structure.js';
import {
  blobSurfaceTargetGeometryPropsChanged,
  blobSurfaceTargetUseGpu,
  type BlobSurfaceTargetProps,
  createBlobSurfaceTargetGeometry,
  createStructureBlobSurfaceTargetTextureMesh,
  setBlobSurfaceTargetGpuUnfit,
} from './blob-surface.js';
import {
  type GaussianSurfaceTargetProps,
  createGaussianSurfaceTargetGeometry,
  createStructureGaussianSurfaceTargetTextureMesh,
  gaussianSurfaceTargetUseGpu,
  gaussianSurfaceTargetGeometryPropsChanged,
} from './gaussian-surface.js';
import {
  type MolecularSurfaceTargetProps,
  createStructureMolecularSurfaceTarget,
  getMolecularSurfaceTargetCoarser,
  isMolecularSurfaceTargetGpuUnfit,
  molecularSurfaceTargetUseGpu,
  molecularSurfaceTargetGeometryPropsChanged,
} from './molecular-surface.js';
import {
  getSitesBoundary,
  createSitesBlobSurfaceGeometry,
  createSitesBlobSurfaceTextureMesh,
  createSitesGaussianSurfaceGeometry,
  createSitesGaussianSurfaceTextureMesh,
  createSitesMolecularSurfaceGeometry,
  createSitesTargetGeometry,
} from './sites.js';
import { createShapeTargetGeometry } from './shape.js';
import {
  createVolumeTargetGeometry,
  createVolumeTargetTextureMesh,
  getVolumeSurfacePoints,
  getVolumeTargetFarStart,
  type VolumeTargetProps,
  volumeTargetGeometryPropsChanged,
  volumeTargetMustRecreate,
  volumeTargetSizeFactorChanged,
  volumeTargetUseGpu,
  volumeTargetUseImpostor,
} from './volume.js';
import type { GeometryUtils } from '@molstar/graphics/geo/geometry/geometry';

import { getTargetStandIn, type ParticleTargetProps } from './params.js';
import { Cylinders } from '@molstar/graphics/geo/geometry/cylinders/cylinders';
import { createTargetSticks, getSticksEnd, isTargetSticks } from './sticks.js';

// ---- Per-target geometry dispatch ------------------------------------------

/** Whether the target is drawn as spheres of its own, sized each (a structure's elements, sites) */
export function isElementTarget(
  target: ParticleTarget,
): target is Extract<ParticleTarget, { kind: 'structure' | 'sites' }> {
  return target.kind === 'structure' || target.kind === 'sites';
}

/**
 * The geometry a target is drawn with (`createTargetGeometry` makes it): structures as sphere impostors or a sphere
 * mesh, or a blob surface; volumes as an isosurface or dots (impostors or a mesh); shapes as their own geometry. What
 * the precompile signatures take without building it (`getTargetGeometryUtils`)
 */
export type TargetGeometryChoice =
  | 'structure-spheres'
  | 'structure-mesh'
  | 'sticks'
  | 'blob-surface'
  | 'blob-surface-gpu'
  | 'gaussian-surface'
  | 'gaussian-surface-gpu'
  | 'molecular-surface'
  | 'molecular-surface-gpu'
  | 'cartoon'
  | 'cartoon-mesh'
  | 'volume-isosurface'
  | 'volume-isosurface-gpu'
  | 'volume-dot-spheres'
  | 'volume-dot-mesh'
  | 'shape';

/**
 * A template (`ParticleTarget` kind `particles`, `ParticleNesting`) is drawn by its leaves, never as a geometry of its
 * own: its list placed whole (its particles' targets drawn)
 */
function templateNotDrawn(): never {
  throw new Error('a particles target (a template) is drawn by its leaves, not as a target geometry');
}

export function getTargetGeometryChoice(
  target: ParticleTarget,
  props: ParticleTargetProps,
  graphics: GraphicsContext | undefined,
): TargetGeometryChoice {
  switch (target.kind) {
    case 'structure':
    case 'sites': {
      const { type } = props as StructureTargetProps;
      if (isTargetSticks(props)) return 'sticks';
      if (type === 'gaussian-surface') {
        return gaussianSurfaceTargetUseGpu(props as GaussianSurfaceTargetProps, graphics)
          ? 'gaussian-surface-gpu'
          : 'gaussian-surface';
      }
      if (type === 'blob-surface') {
        const count = target.kind === 'structure' ? target.structure.elementCount : target.sites.count;
        const of = target.kind === 'structure' ? target.structure : target.sites;
        const { box } = target.kind === 'structure' ? target.structure.boundary : getSitesBoundary(target.sites);
        const gpu = blobSurfaceTargetUseGpu(props as unknown as BlobSurfaceTargetProps, graphics, count, of, box);
        return gpu ? 'blob-surface-gpu' : 'blob-surface';
      }
      if (type === 'molecular-surface') {
        const count = target.kind === 'structure' ? target.structure.elementCount : target.sites.count;
        const of = target.kind === 'structure' ? target.structure : target.sites;
        const gpu = molecularSurfaceTargetUseGpu(props as MolecularSurfaceTargetProps, graphics, count, of);
        return gpu ? 'molecular-surface-gpu' : 'molecular-surface';
      }
      // a structure's traces, sites' where they have one; without, and on a backend without tubes: as spacefill
      const cartoon = getCartoonTargetChoice(target, props as StructureTargetProps, graphics);
      if (cartoon) return cartoon;
      return structureTargetUseImpostor(props as StructureTargetProps, graphics)
        ? 'structure-spheres'
        : 'structure-mesh';
    }
    case 'shape':
      return 'shape';
    case 'volume':
      if ((props as VolumeTargetProps).type !== 'dot') {
        return volumeTargetUseGpu(target.volume, props as VolumeTargetProps, graphics)
          ? 'volume-isosurface-gpu'
          : 'volume-isosurface';
      }
      return volumeTargetUseImpostor(props as VolumeTargetProps, graphics) ? 'volume-dot-spheres' : 'volume-dot-mesh';
    case 'particles':
      return templateNotDrawn();
  }
}

/**
 * A target's props of its far level alone: a surface made on the CPU made as its far octahedron
 * (`createTargetOctahedron`), a cartoon's mesh at its coarsest grid (`CartoonMeshPart`): `true` standing in before its
 * far level, `false` not (its surface made, drawn of `'near'`: its levels without the far one); the representation's,
 * which makes a surface once a view draws a copy of it nearer
 */
export const TargetFarOnly = 'lodFarOnly';

/** With `TargetFarOnly` `'near'`, of a cartoon's mesh: the first of its levels made (`CartoonMeshPart`) */
export const TargetNearLevel = 'lodNearLevel';

/**
 * A surface made on the GPU made as its far octahedron in the vertex arena (`createTargetOctahedronTextureMesh`): a
 * page store's coarsest level of it (`paged-surface-levels.ts`), its member of one kind of object with its grids
 */
export const TargetArenaOctahedron = 'lodArenaOctahedron';

export function getTargetFarOnly(props: ParticleTargetProps) {
  return (props as { [TargetFarOnly]?: boolean | 'near' })[TargetFarOnly];
}

/** Whether `choice` is a surface made on the CPU (of levels in one mesh), its far level an octahedron */
function isMeshSurfaceChoice(choice: TargetGeometryChoice) {
  return (
    choice === 'blob-surface' ||
    choice === 'gaussian-surface' ||
    choice === 'molecular-surface' ||
    choice === 'volume-isosurface'
  );
}

/**
 * What a target's far octahedron is of, and where its far level starts by: its atoms or sites, what a volume's
 * isosurface encloses; none of a target without such a level
 */
export function getTargetSurfacePoints(target: ParticleTarget, props: ParticleTargetProps): SurfacePoints | undefined {
  switch (target.kind) {
    case 'structure':
      return getStructureSurfacePoints(target.structure);
    case 'sites':
      return getSitesSurfacePoints(target.sites);
    case 'volume':
      return (props as VolumeTargetProps).type === 'dot'
        ? undefined
        : getVolumeSurfacePoints(target.volume, props as VolumeTargetProps);
    default:
      return undefined;
  }
}

/** The groups of the surface a target's far octahedron stands for */
function getSurfaceGroupCount(target: ParticleTarget) {
  if (target.kind === 'volume') return target.volume.grid.cells.data.length;
  return target.kind === 'structure' ? target.structure.elementCount : target.kind === 'sites' ? target.sites.count : 1;
}

/**
 * Whether a target of `props` drawn as `choice` is made as its far level alone till a view is near (`TargetFarOnly`):
 * with levels, a surface made on the CPU, and a cartoon's mesh of more grids than one. That mesh with a backend alone:
 * without one no view asks for a finer one
 */
export function isFarOnlyTarget(
  choice: TargetGeometryChoice,
  props: ParticleTargetProps,
  graphics: GraphicsContext | undefined,
) {
  if (!(((props as { lodTolerance?: number }).lodTolerance ?? 0) > 0)) return false;
  if (isMeshSurfaceChoice(choice)) return true;
  return (
    choice === 'cartoon-mesh' && !!graphics && getCartoonMeshStarts(props as unknown as CartoonTargetProps).length > 1
  );
}

/** Whether `choice` is a surface made on the GPU (a level a geometry of its own), its far level an octahedron */
export function isGpuSurfaceChoice(choice: TargetGeometryChoice) {
  return (
    choice === 'blob-surface-gpu' ||
    choice === 'gaussian-surface-gpu' ||
    choice === 'molecular-surface-gpu' ||
    choice === 'volume-isosurface-gpu'
  );
}

/** The utils of the geometry `choice` makes for `target` (a shape's own geometry's) */
export function getTargetGeometryUtils(target: ParticleTarget, choice: TargetGeometryChoice): GeometryUtils<any> {
  switch (choice) {
    case 'structure-spheres':
    case 'volume-dot-spheres':
      return Spheres.Utils;
    case 'shape':
      return Geometry.getUtils((target as Extract<ParticleTarget, { kind: 'shape' }>).shape.geometry as Geometry);
    case 'blob-surface-gpu':
    case 'gaussian-surface-gpu':
    case 'molecular-surface-gpu':
    case 'volume-isosurface-gpu':
      return TextureMesh.Utils;
    case 'cartoon':
      return Tubes.Utils;
    case 'sticks':
      return Cylinders.Utils;
    default:
      return Mesh.Utils;
  }
}

export function createTargetGeometry(
  ctx: VisualContext,
  target: ParticleTarget,
  theme: Theme,
  props: ParticleTargetProps,
  graphics: GraphicsContext | undefined,
  existing?: Geometry,
): Geometry | Promise<Geometry> {
  // the choice the precompile signatures take too (`getTargetGeometryChoice`)
  const choice = getTargetGeometryChoice(target, props, graphics);
  if (choice === 'sticks' && isElementTarget(target)) {
    return createTargetSticks(
      target,
      props,
      graphics,
      existing?.kind === 'cylinders' ? (existing as Cylinders) : undefined,
    );
  }
  // a surface made on the CPU of its far level alone (`TargetFarOnly`): its octahedron, no grid, standing in before
  // its far level till its surface is made (`setTargetFarStandIn`); its surface then without it (`TargetNearOnly`).
  // One made on the GPU the same: its coarsest level the octahedron, a grid's level ended at its far start
  const far = (props as { [TargetFarOnly]?: unknown })[TargetFarOnly];
  const gpu = isGpuSurfaceChoice(choice);
  const isArenaOctahedron = !!(props as { [TargetArenaOctahedron]?: boolean })[TargetArenaOctahedron];
  const points =
    (isArenaOctahedron && gpu) || (far !== undefined && (isMeshSurfaceChoice(choice) || gpu))
      ? getTargetSurfacePoints(target, props)
      : undefined;
  if (gpu && graphics?.compute && isArenaOctahedron && points) {
    return createTargetOctahedronTextureMesh(
      graphics as GraphicsContext & { compute: NonNullable<GraphicsContext['compute']> },
      points,
      getSurfaceGroupCount(target),
      undefined,
      existing?.kind === 'texture-mesh' ? (existing as TextureMesh) : undefined,
      (props as GaussianSurfaceTargetProps).lodArena?.(),
      (props as { lodReach?: number }).lodReach,
    );
  }
  if (points) {
    if (far === 'near' && gpu) {
      const start = getTargetFarStart(points, (props as { lodFarPixels?: number }).lodFarPixels);
      const made = createTargetGeometry(
        ctx,
        target,
        theme,
        { ...props, [TargetFarOnly]: undefined } as ParticleTargetProps,
        graphics,
        existing,
      );
      return Promise.resolve(made).then((g) =>
        capTargetSurfaceLevel(g as Geometry & { readonly lodLevels: ValueCell<LodLevelsValue> }, start),
      );
    }
    if (far === 'near') {
      const made = createTargetGeometry(
        ctx,
        target,
        theme,
        { ...props, [TargetFarOnly]: undefined } as ParticleTargetProps,
        graphics,
        existing,
      );
      return Promise.resolve(made).then((g) => (g.kind === 'mesh' ? dropTargetFarLevel(g as Mesh) : g));
    }
    const tolerance = (props as { lodTolerance?: number }).lodTolerance ?? 0;
    const octahedron = createTargetOctahedron(points);
    if (target.kind === 'volume') {
      const start = getVolumeTargetFarStart(target.volume, props as VolumeTargetProps);
      return setFarLevels(octahedron, start, tolerance, far === true, props as never);
    }
    return setTargetFarLevels(octahedron, points, tolerance, far === true, props as never);
  }
  if (choice === 'cartoon' || choice === 'cartoon-mesh') {
    const { [TargetNearLevel]: level = 0 } = props as { [TargetNearLevel]?: number };
    const part = far === undefined ? undefined : far === 'near' ? level : 'far';
    return createCartoonTarget(ctx, target, props as unknown as CartoonTargetProps, choice, existing, part);
  }
  // a cartoon's mesh (a backend without tubes) not another type's: what reads it as a cartoon's would still (its solid
  // interior, `isCartoonTargetGeometry`)
  if (existing && isCartoonTargetGeometry(existing)) existing = undefined;
  const spheresOrMesh =
    existing?.kind === 'spheres' || existing?.kind === 'mesh' ? (existing as Spheres | Mesh) : undefined;
  switch (target.kind) {
    case 'structure':
      if (choice === 'gaussian-surface-gpu') {
        return createStructureGaussianSurfaceTargetTextureMesh(
          ctx,
          target.structure,
          theme,
          props as GaussianSurfaceTargetProps,
          existing?.kind === 'texture-mesh' ? (existing as TextureMesh) : undefined,
        );
      }
      if (choice === 'gaussian-surface') {
        return createGaussianSurfaceTargetGeometry(
          ctx,
          target.structure,
          theme,
          props as GaussianSurfaceTargetProps,
          existing?.kind === 'mesh' ? (existing as Mesh) : undefined,
        );
      }
      if (choice === 'molecular-surface' || choice === 'molecular-surface-gpu') {
        return createMolecularSurfaceTarget(
          target.structure,
          props as MolecularSurfaceTargetProps,
          choice === 'molecular-surface-gpu',
          existing as Mesh | TextureMesh | undefined,
          (p, gpu, e) => createStructureMolecularSurfaceTarget(ctx, target.structure, theme, p, gpu, e),
        );
      }
      if (choice === 'blob-surface-gpu') {
        return createBlobSurfaceTarget(
          target.structure,
          target.structure.boundary.box,
          props as BlobSurfaceTargetProps,
          (p) =>
            createStructureBlobSurfaceTargetTextureMesh(
              ctx,
              target.structure,
              theme,
              p,
              existing?.kind === 'texture-mesh' ? (existing as TextureMesh) : undefined,
            ),
          (p) => createBlobSurfaceTargetGeometry(ctx, target.structure, theme, p),
        );
      }
      return choice === 'blob-surface'
        ? createBlobSurfaceTargetGeometry(
            ctx,
            target.structure,
            theme,
            props as BlobSurfaceTargetProps,
            existing?.kind === 'mesh' ? (existing as Mesh) : undefined,
          )
        : createStructureTargetGeometry(
            ctx,
            target.structure,
            theme,
            props as StructureTargetProps,
            graphics,
            spheresOrMesh,
          );
    case 'sites':
      if (choice === 'gaussian-surface-gpu') {
        return createSitesGaussianSurfaceTextureMesh(
          ctx,
          target.sites,
          theme,
          props as GaussianSurfaceTargetProps,
          existing?.kind === 'texture-mesh' ? (existing as TextureMesh) : undefined,
        );
      }
      if (choice === 'gaussian-surface') {
        return createSitesGaussianSurfaceGeometry(
          ctx,
          target.sites,
          theme,
          props as GaussianSurfaceTargetProps,
          existing?.kind === 'mesh' ? (existing as Mesh) : undefined,
        );
      }
      if (choice === 'molecular-surface' || choice === 'molecular-surface-gpu') {
        return createMolecularSurfaceTarget(
          target.sites,
          props as MolecularSurfaceTargetProps,
          choice === 'molecular-surface-gpu',
          existing as Mesh | TextureMesh | undefined,
          (p, gpu, e) => createSitesMolecularSurfaceGeometry(ctx, target.sites, theme, p, gpu, e),
        );
      }
      if (choice === 'blob-surface-gpu') {
        return createBlobSurfaceTarget(
          target.sites,
          getSitesBoundary(target.sites).box,
          props as BlobSurfaceTargetProps,
          (p) =>
            createSitesBlobSurfaceTextureMesh(
              ctx,
              target.sites,
              theme,
              p,
              existing?.kind === 'texture-mesh' ? (existing as TextureMesh) : undefined,
            ),
          (p) => createSitesBlobSurfaceGeometry(ctx, target.sites, theme, p),
        );
      }
      return choice === 'blob-surface'
        ? createSitesBlobSurfaceGeometry(
            ctx,
            target.sites,
            theme,
            props as BlobSurfaceTargetProps,
            existing?.kind === 'mesh' ? (existing as Mesh) : undefined,
          )
        : createSitesTargetGeometry(target.sites, theme, props as StructureTargetProps, graphics, spheresOrMesh);
    case 'shape':
      return createShapeTargetGeometry(target.shape, existing);
    case 'volume':
      if (choice === 'volume-isosurface-gpu') {
        return createVolumeTargetTextureMesh(
          graphics as GraphicsContext & { compute: NonNullable<GraphicsContext['compute']> },
          target.volume,
          props as VolumeTargetProps,
          existing?.kind === 'texture-mesh' ? (existing as TextureMesh) : undefined,
        );
      }
      return createVolumeTargetGeometry(ctx, target.volume, theme, props as VolumeTargetProps, graphics, spheresOrMesh);
    case 'particles':
      return templateNotDrawn();
  }
}

/**
 * A blob surface target's geometry, extracted on the GPU (`make`); past its limits (`of`, its structure or sites, marked)
 * the CPU's mesh in its place (`makeCpu`), a level's of its grid alone over its range, and the CPU's from then on
 * (`blobSurfaceTargetUseGpu`)
 */
async function createBlobSurfaceTarget(
  of: object,
  box: Box3D,
  props: BlobSurfaceTargetProps,
  make: (props: BlobSurfaceTargetProps) => Promise<TextureMesh>,
  makeCpu: (props: BlobSurfaceTargetProps) => Promise<Mesh>,
): Promise<Mesh | TextureMesh> {
  try {
    return await make(props);
  } catch (e) {
    if (!(e instanceof BlobSurfaceGpuLimitError)) throw e;
    setBlobSurfaceTargetGpuUnfit(of, box, props);
    if (!props.lodRange) return makeCpu(props);
    return applySurfaceLevel(await makeCpu({ ...props, lodTolerance: 0 }), props, 'blob');
  }
}

/**
 * A molecular surface target's geometry, extracted on the GPU (`gpu`) where it can: where the GPU can't draw it (found
 * as it is extracted: `of`, its structure or sites, marked) a level's at the next coarser grid it can, else the CPU's
 * mesh in its place, a level's of its grid alone over its range, and the CPU's from then on
 * (`molecularSurfaceTargetUseGpu`)
 */
async function createMolecularSurfaceTarget(
  of: object,
  props: MolecularSurfaceTargetProps,
  gpu: boolean,
  existing: Mesh | TextureMesh | undefined,
  make: (
    props: MolecularSurfaceTargetProps,
    gpu: boolean,
    existing?: Mesh | TextureMesh,
  ) => Promise<Mesh | TextureMesh>,
): Promise<Mesh | TextureMesh> {
  if (!gpu) return make(props, false, existing);
  for (let p: MolecularSurfaceTargetProps | undefined = props; p; p = getMolecularSurfaceTargetCoarser(p)) {
    // found before: not computed again
    if (isMolecularSurfaceTargetGpuUnfit(of, p)) continue;
    const surface = await make(p, true, existing);
    if (!isMolecularSurfaceTargetGpuUnfit(of, p)) return surface;
    // an empty surface: its arena's pages returned (one made again in place: by the visual, as another's)
    if (surface !== existing) destroyTargetGeometry(surface);
  }
  if (!props.lodRange) return make(props, false);
  return applySurfaceLevel(await make({ ...props, lodTolerance: 0 }, false), props, 'molecular');
}

export function targetGeometryPropsChanged(
  target: ParticleTarget,
  oldProps: ParticleTargetProps,
  newProps: ParticleTargetProps,
  graphics: GraphicsContext | undefined,
): boolean {
  switch (target.kind) {
    case 'structure':
    case 'sites': {
      // the props hold every type's params side by side: another type is another geometry whatever they hold
      if ((oldProps as StructureTargetProps).type !== (newProps as StructureTargetProps).type) return true;
      const choice = getTargetGeometryChoice(target, newProps, graphics);
      // their thickness a uniform; their level by their end, the pixel size and the least width (`setSticksLevels`)
      if (choice === 'sticks') {
        const [a, b] = [oldProps, newProps] as unknown as {
          stickSize: number;
          stickMinPixels: number;
          lodPixelSize?: number;
        }[];
        return (
          getSticksEnd(a as never) !== getSticksEnd(b as never) ||
          a.stickSize !== b.stickSize ||
          a.stickMinPixels !== b.stickMinPixels ||
          a.lodPixelSize !== b.lodPixelSize
        );
      }
      if (choice === 'cartoon' || choice === 'cartoon-mesh') {
        const before = oldProps as unknown as CartoonTargetProps;
        const now = newProps as unknown as CartoonTargetProps;
        // a tube draws the grid of its quality from the same geometry (`setCartoonTargetLevel`); its surface in a mesh
        // is of that grid
        return (
          cartoonTargetGeometryPropsChanged(before, now) ||
          (choice === 'cartoon-mesh' &&
            (getCartoonTargetFinest(before) !== getCartoonTargetFinest(now) ||
              (oldProps as { [TargetNearLevel]?: number })[TargetNearLevel] !==
                (newProps as { [TargetNearLevel]?: number })[TargetNearLevel]))
        );
      }
      if (choice === 'gaussian-surface' || choice === 'gaussian-surface-gpu') {
        return gaussianSurfaceTargetGeometryPropsChanged(
          oldProps as GaussianSurfaceTargetProps,
          newProps as GaussianSurfaceTargetProps,
        );
      }
      if (choice === 'molecular-surface' || choice === 'molecular-surface-gpu') {
        return molecularSurfaceTargetGeometryPropsChanged(
          oldProps as MolecularSurfaceTargetProps,
          newProps as MolecularSurfaceTargetProps,
        );
      }
      return choice === 'blob-surface' || choice === 'blob-surface-gpu'
        ? blobSurfaceTargetGeometryPropsChanged(oldProps as BlobSurfaceTargetProps, newProps as BlobSurfaceTargetProps)
        : structureTargetGeometryPropsChanged(
            oldProps as StructureTargetProps,
            newProps as StructureTargetProps,
            graphics,
          );
    }
    case 'shape':
      return false;
    case 'volume':
      return volumeTargetGeometryPropsChanged(
        target.volume,
        oldProps as VolumeTargetProps,
        newProps as VolumeTargetProps,
        graphics,
      );
    case 'particles':
      return templateNotDrawn();
  }
}

/** Whether a target's surface is another object by the props */
function surfaceMustRecreate(oldProps: ParticleTargetProps, newProps: ParticleTargetProps) {
  return (
    // another kind of geometry: a mesh or a surface in the vertex arena
    !!(oldProps as GaussianSurfaceTargetProps).tryUseGpu !== !!(newProps as GaussianSurfaceTargetProps).tryUseGpu ||
    // its far level alone or its surface (`TargetFarOnly`)
    (getTargetFarOnly(oldProps) === 'near') !== (getTargetFarOnly(newProps) === 'near') ||
    (getTargetFarOnly(oldProps) === undefined) !== (getTargetFarOnly(newProps) === undefined) ||
    // its octahedron or a grid's surface, both of the vertex arena
    (oldProps as { [TargetArenaOctahedron]?: boolean })[TargetArenaOctahedron] !==
      (newProps as { [TargetArenaOctahedron]?: boolean })[TargetArenaOctahedron]
  );
}

export function targetMustRecreate(
  target: ParticleTarget,
  oldProps: ParticleTargetProps,
  newProps: ParticleTargetProps,
): boolean {
  switch (target.kind) {
    case 'structure':
    case 'sites':
      return (
        structureTargetMustRecreate(oldProps as StructureTargetProps, newProps as StructureTargetProps) ||
        // another material
        getTargetStandIn(oldProps) !== getTargetStandIn(newProps) ||
        surfaceMustRecreate(oldProps, newProps)
      );
    case 'shape':
      return false;
    case 'volume':
      return (
        volumeTargetMustRecreate(oldProps as VolumeTargetProps, newProps as VolumeTargetProps) ||
        // floodfilled on the CPU alone
        (oldProps as VolumeTargetProps).floodfill !== (newProps as VolumeTargetProps).floodfill ||
        surfaceMustRecreate(oldProps, newProps)
      );
    case 'particles':
      return templateNotDrawn();
  }
}

export function targetSizeFactorChanged(
  target: ParticleTarget,
  oldProps: ParticleTargetProps,
  newProps: ParticleTargetProps,
  graphics: GraphicsContext | undefined,
): boolean {
  switch (target.kind) {
    case 'structure':
    case 'sites':
      return structureTargetSizeFactorChanged(
        oldProps as StructureTargetProps,
        newProps as StructureTargetProps,
        graphics,
      );
    case 'shape':
      return false;
    case 'volume':
      return volumeTargetSizeFactorChanged(oldProps as VolumeTargetProps, newProps as VolumeTargetProps, graphics);
    case 'particles':
      return templateNotDrawn();
  }
}

/** Whether a size theme change requires rebuilding the geometry (sphere meshes bake in their radii). */
export function targetSizeThemeAffectsGeometry(
  target: ParticleTarget,
  props: ParticleTargetProps,
  graphics: GraphicsContext | undefined,
): boolean {
  return isElementTarget(target) && !structureTargetUseImpostor(props as StructureTargetProps, graphics);
}

/** how many own a geometry besides its first owner (`shareTargetGeometry`) */
const otherOwners = new WeakMap<Geometry, number>();
/** `geometry` of one owner more: each destroys it (`destroyTargetGeometry`), the last one for good */
export function shareTargetGeometry(geometry: Geometry) {
  otherOwners.set(geometry, (otherOwners.get(geometry) ?? 0) + 1);
  return geometry;
}

/**
 * What a target's geometry holds on the GPU returned: a surface made there its pages, table and triangles of the
 * vertex arena (`TextureMesh.destroy`; twice is once). By who made the geometry, once nothing draws it
 */
export function destroyTargetGeometry(geometry: Geometry) {
  if (geometry.kind !== 'texture-mesh') return;
  const others = otherOwners.get(geometry);
  if (others) {
    otherOwners.set(geometry, others - 1);
    return;
  }
  const mesh = geometry as TextureMesh;
  mesh.vertexTexture.ref.value.destroy();
  mesh.groupTexture.ref.value.destroy();
  mesh.normalTexture.ref.value.destroy();
  TextureMesh.destroy(mesh);
  (mesh.meta as { colorTexture?: { destroy(): void } } | undefined)?.colorTexture?.destroy();
}
