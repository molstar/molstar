/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ValueCell } from '@molstar/core/util/value-cell';
import { Particle, ParticleTarget } from '@molstar/model/model/particles/particle-list';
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
import type { SizeTheme } from '@molstar/graphics/theme/size';
import { UniformSizeTheme } from '@molstar/graphics/theme/size/uniform';
import { Color } from '@molstar/core/util/color';
import { createStructureTargetSizes } from './structure.js';
import { createSitesTargetSizes, getSitesBoundary, setSitesTargetSiteColor } from './sites.js';
import {
  type ColorLevelsProps,
  colorLevelPropsChanged,
  getColorLevels,
  getColorLevelsKind,
  setTargetColorLevels,
} from './color-levels.js';
import { SiteColorParams, type SiteColorProps, setStructureTargetSiteColor } from './site-color.js';
import { isTargetColorConstant } from '@molstar/graphics/theme/color/particle-pages';
import { type SiteColorValues, setSiteColorOff } from '@molstar/graphics/gl/renderable/site-color';

import { type ParticleTargetProps } from './params.js';
import { getVolumeDotStrideStep } from './volume.js';

/**
 * The theme for the values' first colors (`createValues`): uniform where its color is constant over the target's
 * particles (`isTargetColorConstant`), a color evaluated once, then the object's (`createTargetColors`), else as it is
 */
export function getTargetTheme(theme: Theme, indices: OrderedSet<number>): Theme {
  if (!isTargetColorConstant(theme.color, indices)) return theme;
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
  if (isTargetColorConstant(theme.color, indices)) {
    locationIt.reset();
    const color = (theme.color as ColorTheme<any>).color(locationIt.getInstanceLocation(0), false);
    return createObjectColor(color, values);
  }
  return createColors(locationIt, positionIt, theme.color, values);
}

type SiteTypeValues = { readonly dSites?: ValueCell<boolean>; readonly siteTypes?: ValueCell<boolean> };

/** Whether what is drawn tells its sites' types: spheres of quantized sites, the sticks between them */
const isBySiteType = (v: SiteTypeValues) => !!v.dSites?.ref.value || !!v.siteTypes?.ref.value;

/** Whether a geometry's sizes are its elements' (`createElementSizes`): impostors of balls and sticks */
export const hasElementSizes = (geom: Geometry) => geom.kind === 'spheres' || geom.kind === 'cylinders';

/** An element target's sizes as `createElementTargetSizes` makes them for impostors `geom` (by the sites' types where
 * drawn from them), on their own */
export function createElementSizes(
  target: Extract<ParticleTarget, { kind: 'structure' | 'sites' }>,
  theme: Theme,
  geom: Geometry,
): SizeData {
  if (target.kind === 'structure') return createStructureTargetSizes(target.structure, theme);
  const byType =
    geom.kind === 'cylinders' ? { siteTypes: geom.siteTypes } : { dSites: (geom as Spheres).shaderData?.dSites };
  return createSitesTargetSizes(target.sites, theme, undefined, isBySiteType(byType));
}

export function createElementTargetSizes(
  target: Extract<ParticleTarget, { kind: 'structure' | 'sites' }>,
  theme: Theme,
  sizeData: SizeValues,
) {
  if (target.kind === 'structure') createStructureTargetSizes(target.structure, theme, sizeData);
  // by the sites' types where the spheres are drawn from them
  else createSitesTargetSizes(target.sites, theme, sizeData, isBySiteType(sizeData as SiteTypeValues));
}

/**
 * The colors by group of a target of atoms: its levels of color (`setTargetColorLevels`), else its spheres' second
 * color (`setSitesTargetSiteColor`); by the sites' types where the spheres are
 * drawn from them (`dSites`); nothing for other targets. The shaders mix them into a texture's color
 * (`dColorType` texture): a uniform one the object's (`createObjectColor`) where it is on
 */
export function setTargetSiteColor(
  target: ParticleTarget,
  geom: Geometry,
  props: ParticleTargetProps,
  values: unknown,
  /** the list's (`getListLevel`) */
  theme: ColorTheme<any, any>,
  /** the target's particles', for its levels by the list; none: their owner's (a page store) */
  locationIt?: LocationIterator,
) {
  const v = values as SiteColorValues & ColorData & SiteTypeValues & { uGroupCount: ValueCell<number> };
  if (!v.dSiteColor) return;
  const siteProps = props as unknown as SiteColorProps;
  const levelProps = props as unknown as Partial<ColorLevelsProps>;
  const kind = getColorLevelsKind(props, isCartoonTargetGeometry(geom), geom.kind);
  // given levels in place of the spheres' one color by radius
  if (setTargetColorLevels(target, kind, levelProps, v, isBySiteType(v), v.uGroupCount.ref.value, theme, locationIt)) {
    // set
  } else if (
    (geom.kind !== 'spheres' && geom.kind !== 'cylinders') ||
    (target.kind !== 'sites' && target.kind !== 'structure') ||
    getColorLevels(levelProps).length > 0
  ) {
    setSiteColorOff(v);
  } else if (target.kind === 'sites') setSitesTargetSiteColor(target.sites, siteProps, v, isBySiteType(v));
  else setStructureTargetSiteColor(target.structure, siteProps, v);
  if (v.dSiteColor.ref.value !== 'off' && v.colorType.ref.value === 'uniform') {
    createObjectColor(Color.fromNormalizedArray(v.uColor.ref.value, 0), v);
  }
}

/**
 * The props a target's geometry is drawn by: a cartoon's tubes (or their mesh) without the solid interior (thin tubes: a cut one's cap
 * is next to nothing to see, and its passes draw every cut copy's twice more); a volume's dots with levels down to as
 * many whatever their count (`getVolumeDotStrideStep`)
 */
export function getTargetDrawProps(geom: Geometry, props: ParticleTargetProps): ParticleTargetProps {
  if (geom.kind === 'spheres' && (props as { type?: string }).type === 'dot') {
    const { sizeFactor = 1 } = props as { sizeFactor?: number };
    return { ...props, lodStrideStep: getVolumeDotStrideStep(geom.sphereCount, sizeFactor) } as ParticleTargetProps;
  }
  if (!isCartoonTargetGeometry(geom) || !(props as { solidInterior?: boolean }).solidInterior) return props;
  return { ...props, solidInterior: false } as ParticleTargetProps;
}

/** Whether the props of the colors by group changed (`SiteColorParams`, `ColorLevelsParams`) */
export function siteColorPropsChanged(a: ParticleTargetProps, b: ParticleTargetProps) {
  const pa = (a as unknown as Partial<SiteColorProps>).siteColor;
  const pb = (b as unknown as Partial<SiteColorProps>).siteColor;
  return (
    !PD.areEqual(SiteColorParams, { siteColor: pa }, { siteColor: pb }) ||
    colorLevelPropsChanged(a as unknown as Partial<ColorLevelsProps>, b as unknown as Partial<ColorLevelsProps>)
  );
}

/** Whether a volume target is rendered as dots rather than as an isosurface. */
export function isVolumeDot(target: ParticleTarget, props: ParticleTargetProps): boolean {
  return target.kind === 'volume' && (props as { type?: string }).type === 'dot';
}

let _dotSizeTheme: SizeTheme<any> | undefined;
/** The dots of a volume are of one size, their size factor's: the representation's size theme is not theirs */
export function getDotSizeTheme(): SizeTheme<any> {
  if (!_dotSizeTheme) _dotSizeTheme = UniformSizeTheme({} as any, { value: 1 });
  return _dotSizeTheme;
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
