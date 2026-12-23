/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ValueCell } from '@molstar/core/util/value-cell';
import { Particle, ParticleTarget, ParticleValues } from '@molstar/model/model/particles/particle-list';
import { Grid } from '@molstar/model/model/volume/grid';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { Vec4 } from '@molstar/core/math/linear-algebra/3d/vec4';
import { calculateTransformDataBoundingSphere } from '@molstar/graphics/gl/renderable/util';
import type { Theme } from '@molstar/graphics/theme/theme';
import { Geometry } from '@molstar/graphics/geo/geometry/geometry';
import { LocationIterator } from '@molstar/graphics/geo/util/location-iterator';
import { isCartoonTargetGeometry } from './cartoon.js';
import { type ColorData, createColors, createObjectColor } from '@molstar/graphics/geo/geometry/color-data';
import { type SizeData } from '@molstar/graphics/geo/geometry/size-data';
import { OrderedSet } from '@molstar/core/data/int';
import { Spheres } from '@molstar/graphics/geo/geometry/spheres/spheres';
import type { SizeValues } from '@molstar/graphics/gl/renderable/schema';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { Color } from '@molstar/core/util/color';
import { createStructureTargetSizes } from './structure.js';
import { createSitesTargetSizes, getSitesBoundary, setSitesTargetSiteColor } from './sites.js';
import { SiteColorParams, type SiteColorProps, setStructureTargetSiteColor } from './site-color.js';
import type { SiteColorValues } from '@molstar/graphics/gl/renderable/spheres';

import { type ParticleTargetProps } from './params.js';

/**
 * Whether the theme's color is constant over the target's particles (`ColorTheme.particleRuns`: they lie in one run): a
 * color filled, not evaluated a particle (a pack's 31.5 M particles colored by entity)
 */
export function isTargetColorConstant(theme: Theme, indices: OrderedSet<number>) {
  const color = theme.color;
  const runs = color.particleRuns;
  const n = OrderedSet.size(indices);
  if (!runs || color.granularity !== 'instance' || n === 0) return false;
  const first = ParticleValues.runOf(runs, OrderedSet.getAt(indices, 0));
  const last = ParticleValues.runOf(runs, OrderedSet.getAt(indices, n - 1));
  if (last === first) return true;
  // in several runs (a tile-ordered pack's target: a run a tile it is in): of one value where each run it is in is
  // (not the runs between, of other targets)
  const value = runs.values[first];
  let constant = true;
  ParticleValues.forEachRunOf(runs, indices, (r) => {
    if (runs.values[r] === value) return true;
    constant = false;
    return false;
  });
  return constant;
}

/**
 * The theme for the values' first colors (`createValues`): uniform where its color is constant over the target's
 * particles (`isTargetColorConstant`), a color evaluated once, then the object's (`createTargetColors`), else as it is
 */
export function getTargetTheme(theme: Theme, indices: OrderedSet<number>): Theme {
  if (!isTargetColorConstant(theme, indices)) return theme;
  return { ...theme, color: { ...(theme.color as ColorTheme<any>), granularity: 'uniform' } };
}

/**
 * The target's colors: a color constant over its particles the object's (`createObjectColor`: one evaluation, one
 * texel, a merged object keeping each member's; a uniform color would be the merged object's first member's for all),
 * else the theme's (`createColors`)
 */
export function createTargetColors(
  locationIt: LocationIterator,
  positionIt: LocationIterator,
  theme: Theme,
  indices: OrderedSet<number>,
  values: ColorData,
) {
  if (isTargetColorConstant(theme, indices)) {
    locationIt.reset();
    const color = (theme.color as ColorTheme<any>).color(locationIt.getInstanceLocation(0), false);
    return createObjectColor(color, values);
  }
  return createColors(locationIt, positionIt, theme.color, values);
}

/** The sizes of an element target's spheres, an element or site each */
/** An element target's sizes as `createElementTargetSizes` makes them for impostors `geom` (by the sites' types where
 * drawn from them), on their own */
export function createElementSizes(
  target: Extract<ParticleTarget, { kind: 'structure' | 'sites' }>,
  theme: Theme,
  geom: Geometry,
): SizeData {
  if (target.kind === 'structure') return createStructureTargetSizes(target.structure, theme);
  const dSites = (geom as Spheres).shaderData?.dSites?.ref.value;
  return createSitesTargetSizes(target.sites, theme, undefined, !!dSites);
}

export function createElementTargetSizes(
  target: Extract<ParticleTarget, { kind: 'structure' | 'sites' }>,
  theme: Theme,
  sizeData: SizeValues,
) {
  if (target.kind === 'structure') createStructureTargetSizes(target.structure, theme, sizeData);
  // by the sites' types where the spheres are drawn from them
  else
    createSitesTargetSizes(
      target.sites,
      theme,
      sizeData,
      !!(sizeData as { dSites?: ValueCell<boolean> }).dSites?.ref.value,
    );
}

/**
 * The second color of a sites target's spheres (`setSitesTargetSiteColor`): by the sites' types where the spheres are
 * drawn from them (`dSites`); nothing for other targets or geometries. The shaders blend it into a texture's color
 * (`dColorType` texture): a uniform one the object's (`createObjectColor`) where it is on
 */
export function setTargetSiteColor(
  target: ParticleTarget,
  geom: Geometry,
  props: ParticleTargetProps,
  values: unknown,
) {
  if (geom.kind !== 'spheres' || (target.kind !== 'sites' && target.kind !== 'structure')) return;
  const v = values as SiteColorValues & ColorData & { dSites?: ValueCell<boolean> };
  const siteProps = props as unknown as SiteColorProps;
  if (target.kind === 'sites') setSitesTargetSiteColor(target.sites, siteProps, v, !!v.dSites?.ref.value);
  else setStructureTargetSiteColor(target.structure, siteProps, v);
  if (v.dSiteColor.ref.value !== 'off' && v.colorType.ref.value === 'uniform') {
    createObjectColor(Color.fromNormalizedArray(v.uColor.ref.value, 0), v);
  }
}

/**
 * The props a target's geometry is drawn by: a cartoon's tubes (or their mesh) without the solid interior (thin tubes: a cut one's cap
 * is next to nothing to see, and its passes draw every cut copy's twice more)
 */
export function getTargetDrawProps(geom: Geometry, props: ParticleTargetProps): ParticleTargetProps {
  if (!isCartoonTargetGeometry(geom) || !(props as { solidInterior?: boolean }).solidInterior) return props;
  return { ...props, solidInterior: false } as ParticleTargetProps;
}

/** Whether the second color's props changed (`SiteColorParams`) */
export function siteColorPropsChanged(a: ParticleTargetProps, b: ParticleTargetProps) {
  const pa = (a as unknown as Partial<SiteColorProps>).siteColor;
  const pb = (b as unknown as Partial<SiteColorProps>).siteColor;
  return !PD.areEqual(SiteColorParams, { siteColor: pa }, { siteColor: pb });
}

/**
 * The sphere every object of a target is bounded about (`fitTargetInvariantSphere`): its boundary's, of its elements'
 * centers (a structure's, its sites', its particles'; a volume's grid's); none of a shape
 */
export function getTargetBoundarySphere(target: ParticleTarget): Sphere3D | undefined {
  switch (target.kind) {
    case 'structure':
      return target.structure.boundary.sphere;
    case 'sites':
      return getSitesBoundary(target.sites).sphere;
    case 'particles':
      return Particle.getBoundary(target.particles).sphere;
    case 'volume':
      return Grid.getBoundingSphere(target.volume.grid);
    default:
      return undefined;
  }
}

/**
 * A target's object's invariant sphere as its target's boundary sphere (`getTargetBoundarySphere`), expanded to hold the
 * geometry's own; as it is for a shape. Why: each kind's geometry bounds itself (a cartoon's tubes by their points, a
 * surface's far octahedron by its vertices), up to 18 Å apart for one target; about one center every kind of a copy
 * fades by the copy's distance (`dLodFadeInstance`) at one point, a hand-over between two kinds drawn by one at every
 * pixel. After every computation of the sphere from the geometry (`updateBoundingSphere`)
 */
export function fitTargetInvariantSphere(values: TargetSphereValues, target: ParticleTarget) {
  const boundary = getTargetBoundarySphere(target);
  if (!boundary) return false;
  const sphere = values.invariantBoundingSphere.ref.value;
  if (Vec3.exactEquals(sphere.center, boundary.center)) return false;
  const radius = Vec3.distance(sphere.center, boundary.center) + sphere.radius;
  const fitted = Sphere3D.create(Vec3.clone(boundary.center), radius);
  ValueCell.update(values.invariantBoundingSphere, fitted);
  // what the shaders read of it (a copy's level, its fade's distance) and the instances' bounds: as the geometry's
  // `updateBoundingSphere` sets them, or the GPU picks a copy's level by another sphere than the CPU made it for
  const u = values.uInvariantBoundingSphere;
  if (u) ValueCell.update(u, Vec4.fromSphere(u.ref.value, fitted));
  if (values.instanceCount.ref.value > 0) {
    ValueCell.update(values.boundingSphere, calculateTransformDataBoundingSphere(fitted, values as never));
  }
  return true;
}

/** the values `fitTargetInvariantSphere` sets: a geometry's, its instances' */
interface TargetSphereValues {
  readonly invariantBoundingSphere: ValueCell<Sphere3D>;
  readonly uInvariantBoundingSphere?: ValueCell<Vec4>;
  readonly boundingSphere: ValueCell<Sphere3D>;
  readonly instanceCount: ValueCell<number>;
}
