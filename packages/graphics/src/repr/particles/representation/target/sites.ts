/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ValueCell } from '@molstar/core/util';
import { Box3D, Sphere3D } from '@molstar/core/math/geometry';
import type { Boundary } from '@molstar/core/math/geometry/boundary';
import { BoundaryHelper } from '@molstar/core/math/geometry/boundary-helper';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { OrderedSet } from '@molstar/core/data/int';
import { fillSerial } from '@molstar/core/util/array';
import { packIntToRGBArray } from '@molstar/core/util/number-packing';
import { NullLocation } from '@molstar/model/model/location';
import { ParticleSites } from '@molstar/model/model/particles/particle-list';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { MeshBuilder } from '@molstar/graphics/geo/geometry/mesh/mesh-builder';
import { addSphere } from '@molstar/graphics/geo/geometry/mesh/builder/sphere';
import { sphereVertexCount } from '@molstar/graphics/geo/primitive/sphere';
import { Spheres } from '@molstar/graphics/geo/geometry/spheres/spheres';
import { SpheresBuilder } from '@molstar/graphics/geo/geometry/spheres/spheres-builder';
import {
  type SizeData,
  createTextureSize,
  createValueSize,
  createSiteTypeSize,
  sizeDataFactor,
} from '@molstar/graphics/geo/geometry/size-data';
import { createDataArray } from '@molstar/graphics/gl/renderable/util';
import { type SiteColorValues, setSiteColorOff } from '@molstar/graphics/gl/renderable/site-color';
import { ElementSymbolColors, elementNumberColor } from '@molstar/graphics/theme/color/element-symbol';
import { Color } from '@molstar/core/util/color';
import { getSiteColorArray, type SiteColorProps, setSiteColorTable } from './site-color.js';
import type { PackedAtoms } from '@molstar/graphics/gl/compute/packed-atoms';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { Theme } from '@molstar/graphics/theme/theme';
import { computeMarchingCubesMesh } from '@molstar/graphics/geo/util/marching-cubes/algorithm';
import type { VisualContext } from '../../../visual.js';
import { computePositionBlobSurface, DefaultBlobDensityProps } from '../../../structure/visual/util/blob-surface.js';
import { getSizeScale, type StructureTargetProps, structureTargetUseImpostor } from './structure.js';
import {
  type BlobSurfaceTargetProps,
  createBlobSurfaceTargetTextureMesh,
  setBlobSurfaceTargetLevels,
} from './blob-surface.js';
import { getBlobSurfaceAtoms } from '../../../structure/visual/util/blob-surface-gpu.js';
import {
  type GaussianSurfaceTargetProps,
  GaussianSurfaceTargetLevelGrids,
  createGaussianDensitySurface,
  createGaussianSurfaceTargetTextureMesh,
  getGaussianSurfaceTargetOffset,
} from './gaussian-surface.js';
import { getAtomSurface, getAtomSurfaceFit, getSitesSurfaceMaxGrid, setTargetSurfaceLevels } from './surface-levels.js';
import { getSitesSurfacePoints, measureSurfacePoints } from './surface-points.js';
import { getSitesDimension } from './dimension.js';
import type { TextureMesh } from '@molstar/graphics/geo/geometry/texture-mesh/texture-mesh';
import { GaussianDensityCPU } from '@molstar/core/math/geometry/gaussian-density/cpu';
import { calcMolecularSurface } from '@molstar/core/math/geometry/molecular-surface';
import { Task } from '@molstar/core/task';
import {
  getMolecularSurfaceComputeInput,
  getPackedMolecularSurfaceComputeInput,
} from '../../../structure/visual/util/molecular-surface.js';
import {
  createMolecularSurfaceTargetLevel,
  createMolecularSurfaceTargetTextureMesh,
  MolecularSurfaceTargetLevelGrids,
  type MolecularSurfaceTargetProps,
} from './molecular-surface.js';
import { DefaultGaussianDensityProps } from '../../../structure/visual/util/gaussian.js';
import { getDenseFieldResolution, getReasonableResolution } from '../../../structure/visual/util/common.js';

// A target of sites (`ParticleTarget` kind `sites`): drawn as a structure target is (`structure.ts`), from the sites'
// positions and radii, not a structure's elements; a site's index its group. Read a site at a time
// (`ParticleSites.getPosition`, `getRadius`): a pack's quantized sites read in place, no decoded arrays made; the impostors
// drawn from them as they are (`Spheres.fromSites`, WebGL2 and WebGPU), no copy of the centers.

/** A site's radius as the size theme gives it: the physical radius by the theme's scale, or the uniform size */
function getSiteRadius(sites: ParticleSites, theme: Theme): (index: number) => number {
  if (theme.size.granularity === 'uniform') {
    const size = theme.size.size(NullLocation);
    return () => size;
  }
  const scale = getSizeScale(theme);
  return (i) => ParticleSites.getRadius(sites, i) * scale;
}

/**
 * The largest of the sites' radii as the size theme gives them (`getSiteRadius`): a uniform size as it is, a pack's
 * quantized sites by their types read in place (the largest type present, by the theme's scale), not a radius read a
 * site (20.3 M of the yeast cell)
 */
function getSitesMaxRadius(sites: ParticleSites, theme: Theme, radius: (index: number) => number): number {
  const { count } = sites;
  if (count === 0) return 0;
  if (theme.size.granularity === 'uniform') return radius(0);
  const q = sites.quantized;
  if (!q) {
    let max = 0;
    for (let i = 0; i < count; ++i) max = Math.max(max, radius(i));
    return max;
  }
  let max = maxTypeRadii.get(sites);
  if (max === undefined) {
    const { data, typeRadii } = q;
    max = 0;
    for (let o = 3, ol = count * 4; o < ol; o += 4) {
      const r = typeRadii[data[o] & 0xffff];
      if (r > max) max = r;
    }
    maxTypeRadii.set(sites, max);
  }
  return max * getSizeScale(theme);
}
/** the largest radius of quantized sites' types present: asked for each surface of a target */
const maxTypeRadii = new WeakMap<ParticleSites, number>();

/** The mean of the sites' radii as the size theme gives them */
function getSitesMeanRadius(sites: ParticleSites, theme: Theme, radius: (index: number) => number) {
  if (sites.count === 0) return 0;
  if (theme.size.granularity === 'uniform') return radius(0);
  return (measureSurfacePoints(getSitesSurfacePoints(sites)).radii / sites.count) * getSizeScale(theme);
}

/** The sites' positions as their coordinates' arrays (`PositionData`) */
function getSitesPosition(sites: ParticleSites) {
  const { count } = sites;
  const x = new Float32Array(count);
  const y = new Float32Array(count);
  const z = new Float32Array(count);
  const p = Vec3();
  for (let i = 0; i < count; ++i) {
    ParticleSites.getPosition(sites, i, p);
    x[i] = p[0];
    y[i] = p[1];
    z[i] = p[2];
  }
  return { x, y, z, indices: OrderedSet.ofBounds(0, count), id: fillSerial(new Uint32Array(count)) };
}

/**
 * The box of sites `[start, end)`, as `Box3D.computeBounding` of their float32 positions (`getFastBoundary`'s): a
 * pack's quantized ones by their integers' extremes, decoded once (float32's rounding is monotonic: the same box), no
 * decoded array made (the yeast cell's 20.3 M sites)
 */
function getSitesBox(sites: ParticleSites, start: number, end: number, chain: number): Box3D {
  const q = sites.quantized;
  const min = [Infinity, Infinity, Infinity];
  const max = [-Infinity, -Infinity, -Infinity];
  if (q) {
    const { data, origin, scale } = q;
    // the chain's extremes as a pack has them, else from its sites
    const e = q.extremes ?? ParticleSites.getQuantizedExtremes(data, start, end, extremesScratch);
    const o = q.extremes ? chain * 6 : 0;
    for (let a = 0; a < 3; ++a) {
      min[a] = e[o + a];
      max[a] = e[o + 3 + a];
    }
    // the decoded float32s of the extremes (`getSitesPosition`'s values); a scale not above 0 flips nothing: `ofQuantized`'s
    // scale is a step, positive
    for (let a = 0; a < 3; ++a) {
      min[a] = Math.fround(origin[a] + min[a] * scale);
      max[a] = Math.fround(origin[a] + max[a] * scale);
    }
  } else {
    const p = sites.positions;
    for (let o = start * 3, ol = end * 3; o < ol; o += 3) {
      for (let a = 0; a < 3; ++a) {
        const v = p[o + a];
        if (v < min[a]) min[a] = v;
        if (v > max[a]) max[a] = v;
      }
    }
  }
  return Box3D.create(Vec3.create(min[0], min[1], min[2]), Vec3.create(max[0], max[1], max[2]));
}

const extremesScratch = new Int16Array(6);
const boundaries = new WeakMap<ParticleSites, Boundary>();
const boundaryHelperCoarse = new BoundaryHelper('14');
const boundaryHelperFine = new BoundaryHelper('98');
/**
 * The boundary of the sites, as a target structure's (`computeStructureBoundary`: over its units' fast boundaries, their
 * boxes' spheres, a chain a unit): the bounds the impostors' level of detail is chosen by (their size on screen) and the
 * scene's sphere merges, and the blob surface's grid
 */
export function getSitesBoundary(sites: ParticleSites): Boundary {
  let boundary = boundaries.get(sites);
  if (!boundary) {
    const offsets = sites.chains?.offsets;
    const spheres: Sphere3D[] = [];
    if (offsets && offsets.length > 2) {
      for (let c = 0; c + 1 < offsets.length; ++c) {
        if (offsets[c + 1] === offsets[c]) continue;
        spheres.push(Sphere3D.fromBox3D(Sphere3D(), getSitesBox(sites, offsets[c], offsets[c + 1], c)));
      }
    } else {
      spheres.push(Sphere3D.fromBox3D(Sphere3D(), getSitesBox(sites, 0, sites.count, 0)));
    }
    // the coarse helper above 10k extrema, as a structure's (8 a box's sphere)
    const helper = spheres.length * 8 > 10_000 ? boundaryHelperCoarse : boundaryHelperFine;
    helper.reset();
    for (const s of spheres) helper.includeSphere(s);
    helper.finishedIncludeStep();
    for (const s of spheres) helper.radiusSphere(s);
    boundary = { box: helper.getBox(), sphere: helper.getSphere() };
    boundaries.set(sites, boundary);
  }
  return boundary;
}

/** Build the geometry for a sites target: impostor spheres or a sphere mesh, as `createStructureTargetGeometry` */
export function createSitesTargetGeometry(
  sites: ParticleSites,
  theme: Theme,
  props: StructureTargetProps,
  graphics?: GraphicsContext,
  existing?: Spheres | Mesh,
): Spheres | Mesh {
  const { count } = sites;
  const radius = getSiteRadius(sites, theme);
  const p = Vec3();
  const maxRadius = getSitesMaxRadius(sites, theme, radius);
  const boundingSphere = Sphere3D.expand(
    Sphere3D(),
    getSitesBoundary(sites).sphere,
    maxRadius * props.sizeFactor + 0.05,
  );

  // the sites' layout (a sheet, a fiber, compact): their levels' strides and scales by it, a coarse site's scale too
  const dimension = getSitesDimension(sites);

  if (structureTargetUseImpostor(props, graphics)) {
    // radii are supplied as size data (`createSitesTargetSizes`), the geometry only holds centers: a pack's quantized
    // ones as they are (8 bytes a site, a view of the file), else a copy as floats
    const q = sites.quantized;
    if (q && Spheres.isSitesSupported(graphics)) {
      const reuse = existing?.kind === 'spheres' ? existing : undefined;
      // coarse sites (`ParticleSites.stride`) drawn as their stride's level of detail
      const s = Spheres.fromSites(
        { data: q.data, origin: q.origin, scale: q.scale, stride: sites.stride, dimension },
        count,
        reuse,
      );
      if (count > 0) s.setBoundingSphere(boundingSphere);
      return s;
    }
    const builder = SpheresBuilder.create(count, count / 2, existing?.kind === 'spheres' ? existing : undefined);
    for (let i = 0; i < count; ++i) {
      ParticleSites.getPosition(sites, i, p);
      builder.add(p[0], p[1], p[2], i);
    }
    // coarse sites drawn as their stride's level of detail, as quantized ones (WebGL1: none quantized)
    const s = builder.getSpheres(sites.stride, dimension);
    if (count > 0) s.setBoundingSphere(boundingSphere);
    return s;
  }
  // meshes carry no size data: the radius baked into the vertices; coarse sites' larger by their stride's cube root
  // whatever the layout (no levels of detail for meshes: drawn so at every distance, the near too, where a fiber's
  // stride root would be its stride, spheres ten times as large at 10; the sample's volume kept, as a coarse node's,
  // `ParticleList.scales`)
  const { detail } = props;
  const sizeFactor = props.sizeFactor * Math.cbrt(Math.max(1, sites.stride ?? 1));
  const vertexCount = count * sphereVertexCount(detail);
  const state = MeshBuilder.createState(vertexCount, vertexCount / 2, existing?.kind === 'mesh' ? existing : undefined);
  for (let i = 0; i < count; ++i) {
    state.currentGroup = i;
    addSphere(state, ParticleSites.getPosition(sites, i, p), radius(i) * sizeFactor, detail);
  }
  const m = MeshBuilder.getMesh(state);
  if (count > 0) {
    m.setBoundingSphere(Sphere3D.expand(Sphere3D(), getSitesBoundary(sites).sphere, maxRadius * sizeFactor + 0.05));
  }
  return m;
}

/**
 * The sizes of a sites target a site each, as `createStructureTargetSizes`: its physical radius, or a uniform size;
 * `bySiteType` (its spheres drawn from a pack's quantized sites, `dSites`) a table of the radii by type, read by the
 * site's type (`siteType` sizes: a few entries, not one a site)
 */
export function createSitesTargetSizes(
  sites: ParticleSites,
  theme: Theme,
  sizeData?: SizeData,
  bySiteType = false,
): SizeData {
  if (theme.size.granularity === 'uniform') {
    return createValueSize(theme.size.size(NullLocation), sizeData);
  }
  const scale = getSizeScale(theme);
  const q = sites.quantized;
  if (bySiteType && q) {
    return createSiteTypeSize(
      Array.from(q.typeRadii, (r) => r * scale),
      sizeData,
    );
  }
  const { count } = sites;
  const sizes = createDataArray(Math.max(1, count), 4, Uint8Array, sizeData?.tSize.ref.value.array);
  for (let i = 0; i < count; ++i) {
    packIntToRGBArray(ParticleSites.getRadius(sites, i) * scale * sizeDataFactor, sizes.array, i * 4);
  }
  return createTextureSize(sizes, 'group', sizeData);
}

const CarbonNumber = 6;

/**
 * The second color of a sites target's spheres (`SiteColorValues`): off where asked or where the sites' elements are not
 * known; else by the sites' types where the spheres are drawn from them (`bySiteType`: a texel a type) or by group (a
 * texel a site); a carbon's alpha 0 where it keeps the particle's color
 */
export function setSitesTargetSiteColor(
  sites: ParticleSites,
  props: SiteColorProps,
  values: SiteColorValues,
  bySiteType: boolean,
) {
  const p = props.siteColor;
  if (!p || p.name === 'off' || !ParticleSites.hasElements(sites)) {
    setSiteColorOff(values);
    return;
  }
  const keepCarbon = p.params.carbonColor === 'particle';
  const typeElements = bySiteType ? sites.quantized?.typeElements : undefined;
  const count = typeElements ? typeElements.length : sites.count;
  const table = createDataArray(Math.max(1, count), 4, Uint8Array, getSiteColorArray(values));
  const { array } = table;
  for (let i = 0; i < count; ++i) {
    const element = typeElements ? typeElements[i] : ParticleSites.getElement(sites, i);
    Color.toArray(elementNumberColor(ElementSymbolColors, element), array, i * 4);
    array[i * 4 + 3] = keepCarbon && element === CarbonNumber ? 0 : 255;
  }
  setSiteColorTable(values, table, typeElements ? 'siteType' : 'group', p.params);
}

/**
 * The defines a sites target's impostors take from its data (the precompile's signatures, which see none:
 * `getGeometrySignatures` of an empty geometry): drawn from the quantized sites where supported (`dSites`,
 * `createSitesTargetGeometry`), their second color by type there, else by group, off without elements
 * (`setSitesTargetSiteColor`)
 */
export function getSitesSignatureDefines(
  sites: ParticleSites,
  props: SiteColorProps,
  graphics: GraphicsContext | undefined,
): { readonly dSites: readonly boolean[]; readonly dSiteColor: readonly string[] } {
  const quantized = !!sites.quantized && Spheres.isSitesSupported(graphics);
  const second = props.siteColor?.name === 'element' && ParticleSites.hasElements(sites);
  return { dSites: [quantized], dSiteColor: [second ? (quantized ? 'siteType' : 'group') : 'off'] };
}

/** The Gaussian surface of a sites target, as `createGaussianSurfaceTargetGeometry` of a structure's */
export async function createSitesGaussianSurfaceGeometry(
  ctx: VisualContext,
  sites: ParticleSites,
  theme: Theme,
  props: GaussianSurfaceTargetProps,
  existing?: Mesh,
): Promise<Mesh> {
  const position = getSitesPosition(sites);
  const boundary = getSitesBoundary(sites);
  const radius = getSiteRadius(sites, theme);
  const points = getSitesSurfacePoints(sites);
  const fit = getAtomSurfaceFit(points, getSitesSurfaceMaxGrid(sites), getAtomSurface('gaussian', theme, props));
  const level = async (own: GaussianSurfaceTargetProps, mesh?: Mesh) => {
    const density = await GaussianDensityCPU(ctx.runtime, position, boundary.box, radius, {
      ...DefaultGaussianDensityProps,
      resolution: getDenseFieldResolution(boundary.box, own.resolution),
      radiusOffset: getGaussianSurfaceTargetOffset(own),
      smoothness: own.smoothness,
    });
    return createGaussianDensitySurface(ctx, density, boundary.sphere, own, mesh);
  };
  const { surface, resolution } = await level(props, existing);
  return setTargetSurfaceLevels(
    surface,
    resolution,
    props.lodTolerance,
    GaussianSurfaceTargetLevelGrids,
    async (grid) => (await level({ ...props, resolution: grid, lodRadiusOffset: fit.getOffset(grid) })).surface,
    fit.maxGrid,
    props,
    points,
  );
}

/** The molecular surface of a sites target, as `createMolecularSurfaceTargetGeometry` of a structure's */
export async function createSitesMolecularSurfaceGeometry(
  ctx: VisualContext,
  sites: ParticleSites,
  theme: Theme,
  props: MolecularSurfaceTargetProps,
  gpu = false,
  existing?: Mesh | TextureMesh,
): Promise<Mesh | TextureMesh> {
  const boundary = getSitesBoundary(sites);
  const siteRadius = getSiteRadius(sites, theme);
  // the CPU field's alone: the GPU reads a pack's sites as they are
  let cpuInput: ReturnType<typeof getCpuInput> | undefined;
  /** what the radii of the surface of `props` are offset by (a level's) */
  const ownOffset = props.lodRadiusOffset ?? 0;
  function getCpuInput(offset: number) {
    const position = getSitesPosition(sites);
    // the probe's with a site's own, as the field wants them
    const radius = new Float32Array(sites.count);
    let maxRadius = 0;
    for (let i = 0; i < sites.count; ++i) {
      const r = siteRadius(i) + offset;
      if (r > maxRadius) maxRadius = r;
      radius[i] = r + props.probeRadius;
    }
    return { position: { ...position, radius }, maxRadius, offset };
  }
  const field = (resolution: number, runtime = ctx.runtime, offset = ownOffset) => {
    if (cpuInput?.offset !== offset) cpuInput = getCpuInput(offset);
    return calcMolecularSurface(
      runtime,
      cpuInput.position,
      boundary,
      cpuInput.maxRadius,
      boundary.box,
      { probeRadius: props.probeRadius, resolution: getReasonableResolution(boundary.box, resolution) },
      { bricks: true },
    );
  };
  const level = async (resolution: number, offset: number, mesh?: Mesh) => {
    const data = await field(resolution, ctx.runtime, offset);
    return createMolecularSurfaceTargetLevel(ctx, data, boundary.sphere, props.probeRadius, mesh);
  };
  if (gpu) {
    const packed = getSitesPackedAtoms(sites, theme, siteRadius, ownOffset);
    // extracted on the GPU at the grid of `props` alone (`createMolecularSurfaceTargetTextureMesh`)
    return createMolecularSurfaceTargetTextureMesh(
      ctx,
      packed
        ? getPackedMolecularSurfaceComputeInput(
            packed.atoms,
            { max: packed.maxRadius, mean: getSitesMeanRadius(sites, theme, siteRadius) + ownOffset },
            props.probeRadius,
            boundary.box,
            props,
            props.lodAtoms,
          )
        : getMolecularSurfaceComputeInput(
            getSitesPosition(sites),
            (i) => siteRadius(i) + ownOffset,
            props.probeRadius,
            boundary.box,
            props,
          ),
      boundary.sphere,
      sites.count,
      sites,
      // on its own context after the update's (an extraction again)
      (own) =>
        own
          ? Task.create('Molecular Surface', (runtime) => field(props.resolution, runtime)).run()
          : field(props.resolution),
      props,
      existing?.kind === 'texture-mesh' ? existing : undefined,
    );
  }
  const { surface, resolution } = await level(
    props.resolution,
    ownOffset,
    existing?.kind === 'mesh' ? existing : undefined,
  );
  const points = getSitesSurfacePoints(sites);
  const fit = getAtomSurfaceFit(points, getSitesSurfaceMaxGrid(sites), getAtomSurface('molecular', theme));
  return setTargetSurfaceLevels(
    surface,
    resolution,
    props.lodTolerance,
    MolecularSurfaceTargetLevelGrids,
    async (grid) => (await level(grid, fit.getOffset(grid))).surface,
    fit.maxGrid,
    props,
    points,
  );
}

/** The Gaussian surface of a sites target extracted on the GPU (`createGaussianSurfaceTargetTextureMesh`) */
export function createSitesGaussianSurfaceTextureMesh(
  ctx: VisualContext,
  sites: ParticleSites,
  theme: Theme,
  props: GaussianSurfaceTargetProps,
  existing?: TextureMesh,
) {
  const { box, sphere } = getSitesBoundary(sites);
  const radius = getSiteRadius(sites, theme);
  return createGaussianSurfaceTargetTextureMesh(
    ctx,
    () => getSitesPosition(sites),
    box,
    sphere,
    radius,
    sites.count,
    props,
    existing,
    getSitesPackedAtoms(sites, theme, radius, getGaussianSurfaceTargetOffset(props)),
  );
}

/** A pack's quantized sites as the kernels read them, their radii as the size theme gives them and `offset` */
function getSitesPackedAtoms(
  sites: ParticleSites,
  theme: Theme,
  radius: (index: number) => number,
  offset: number,
): { atoms: PackedAtoms; maxRadius: number } | undefined {
  const { quantized: q, count } = sites;
  if (!q || count === 0) return undefined;
  const { data, origin, scale, typeRadii } = q;
  const uniform = theme.size.granularity === 'uniform';
  const sizeScale = uniform ? 1 : getSizeScale(theme);
  const radii = typeRadii.map((r) => (uniform ? radius(0) : r * sizeScale) + offset);
  return {
    atoms: { count, data, origin, scale, radii },
    maxRadius: Math.max(0, getSitesMaxRadius(sites, theme, radius) + offset),
  };
}

/** The blob surface of a sites target, as `createBlobSurfaceTargetGeometry` of a structure's */
export async function createSitesBlobSurfaceGeometry(
  ctx: VisualContext,
  sites: ParticleSites,
  theme: Theme,
  props: BlobSurfaceTargetProps,
  existing?: Mesh,
): Promise<Mesh> {
  const surface = await createSitesBlobSurfaceLevel(ctx, sites, theme, props, existing);
  return setBlobSurfaceTargetLevels(
    surface,
    props,
    (level) => createSitesBlobSurfaceLevel(ctx, sites, theme, level),
    getSitesSurfacePoints(sites),
  );
}

/** The blob surface of a sites target extracted on the GPU (`createBlobSurfaceTargetTextureMesh`) */
export function createSitesBlobSurfaceTextureMesh(
  ctx: VisualContext,
  sites: ParticleSites,
  theme: Theme,
  props: BlobSurfaceTargetProps,
  existing?: TextureMesh,
) {
  const { box, sphere } = getSitesBoundary(sites);
  const radius = getSiteRadius(sites, theme);
  // the offset the blobs' own
  const packed = getSitesPackedAtoms(sites, theme, radius, 0);
  const atoms = packed
    ? { count: sites.count, packed: packed.atoms, maxRadius: packed.maxRadius, box, store: props.lodAtoms }
    : getBlobSurfaceAtoms(getSitesPosition(sites), box, radius);
  return createBlobSurfaceTargetTextureMesh(ctx, atoms, sphere, props, existing);
}

/** A sites target's blob surface at the grid of `props` alone */
async function createSitesBlobSurfaceLevel(
  ctx: VisualContext,
  sites: ParticleSites,
  theme: Theme,
  props: BlobSurfaceTargetProps,
  existing?: Mesh,
): Promise<Mesh> {
  const { blobSize, blobMethod, resolution, adjustResolution, blobShape, radiusOffset, smoothness } = props;
  // the positions as their coordinates' arrays for the density only
  const position = getSitesPosition(sites);
  const boundary = getSitesBoundary(sites);
  const { transform, field, idField, radiusFactor, maxRadius } = await computePositionBlobSurface(
    position,
    boundary,
    getSiteRadius(sites, theme),
    {
      ...DefaultBlobDensityProps,
      blobSize,
      blobMethod,
      resolution,
      adjustResolution,
      blobShape,
      radiusOffset,
      smoothness,
    },
  ).runInContext(ctx.runtime);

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
  const extraRadius = radiusOffset * (1 + Math.exp(-smoothness));
  surface.setBoundingSphere(Sphere3D.expand(Sphere3D(), boundary.sphere, maxRadius + extraRadius));
  return surface;
}
