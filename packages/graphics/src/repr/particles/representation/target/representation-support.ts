/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { OrderedSet } from '@molstar/core/data/int';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { getLodPixelLevelCount } from '@molstar/graphics/geo/geometry/lod-levels';
import type { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { MeshLodFade } from '@molstar/graphics/geo/geometry/mesh/mesh-levels';
import type { LodFadeBy } from '@molstar/graphics/gl/lod-pixels';
import type { ObjectSignature } from '@molstar/graphics/gl/precompile';
import { InstanceStorageLimits } from '@molstar/graphics/gl/instance-storage';
import { canCullOnGpu } from '@molstar/graphics/gl/renderable/merged';
import type { Theme } from '@molstar/graphics/theme/theme';
import {
  getParticleTargetGroups,
  Particle,
  type ParticleList,
  type ParticleTarget,
} from '@molstar/model/model/particles/particle-list';
import { ParticleNesting } from '@molstar/model/model/particles/particle-nesting';
import { ParticleDensityGrid } from '@molstar/model/model/particles/particle-tile-opaque';
import { ParticleTiles } from '@molstar/model/model/particles/particle-tiles';
import {
  getGeometrySignatures,
  getSurfaceSignatureDefines,
  type SignatureContext,
  type SignatureDefines,
  uniqueSignatures,
  withMergedSignatures,
} from '../../../signatures.js';
import type { RepresentationContext } from '../../../representation.js';
import {
  createParticleTargetPropsProvider,
  isTargetOccluderOff,
  type ParticleTargetProps,
  ParticleTargetRepresentationParams,
  type ParticleTargetRepresentationProps,
} from './common.js';
import { getTargetKinds } from './params.js';
import { getTargetGeometryChoice, getTargetGeometryUtils, isFarOnlyTarget, isGpuSurfaceChoice } from './geometry.js';
import { hasSurfaceTargetGpuLevels } from './surface-gpu-levels.js';
import { getTargetGpuCulling, isPosesGeometry } from './particle-transform.js';
import { getTemplates } from './expanded.js';
import { type ColorLevelsProps, getColorLevels, getColorLevelsDefines } from './color-levels.js';
import { createListLevel, type ListColoring, type ListLevel, setColorThemeList } from './list-levels.js';
import { getStructureSignatureDefines, type SiteColorProps } from './site-color.js';
import { getSitesSignatureDefines } from './sites.js';

/**
 * The signatures of the targets of the particle list (`ctx.data`), as `createOrUpdate` draws them: per target with
 * particles, the geometry it is drawn with (`getTargetGeometryChoice`) with its props, colored per particle, sized as
 * the visual sizes it (a structure's impostors per element, volume dots uniformly); merged per geometry type as their
 * counts decide. None without data: every kind the params configure would compile many pipelines a list never draws,
 * and the representation prepares with its data when added and updated
 */
export function getParticleTargetSignatures(
  props: ParticleTargetRepresentationProps,
  ctx: SignatureContext,
): ObjectSignature[] {
  const particles = ctx.data;
  // a slot list's object: compiled as it is first drawn (its pages' targets not grouped); a tile-ordered list's too
  // where drawn as its tiles' slot list (`ParticleTileView.ofWhole`, culled on the GPU)
  if (!Particle.is(particles) || !particles.targetMapping?.size || particles.pages) return [];
  // an untiled one too where the store draws every list (`pageStore` on)
  if (ctx.graphics && canCullOnGpu(ctx.graphics) && (ParticleTiles.getDirectory(particles) || props.pageStore === 'on'))
    return [];
  const groups = getParticleTargetGroups(particles);
  // the same targets, groups, props and context as last: a list moved as a whole (the release of a move), where each
  // target's signatures cost a visual's values (848 targets of a cellpack model: 80 ms)
  const key = JSON.stringify([props, ctx.color, ctx.size, ctx.layers]);
  const occluderGrid = mayHaveOccluderGrid(props, particles);
  const withGrid = (signatures: ObjectSignature[]) =>
    occluderGrid ? signatures.map((s) => ({ ...s, occluderGrid })) : signatures.slice();
  const cached = signaturesCache.get(particles.targetMapping);
  if (cached && cached.groups === groups && cached.graphics === ctx.graphics && cached.key === key) {
    return withGrid(cached.signatures);
  }
  const signatures = computeParticleTargetSignatures(props, ctx, particles, groups);
  signaturesCache.set(particles.targetMapping, { groups, graphics: ctx.graphics, key, signatures });
  return withGrid(signatures);
}

/** Whether the list's objects get an occluder grid (the representation's `setOccluder`), where it is not moved */
function mayHaveOccluderGrid(props: ParticleTargetRepresentationProps, particles: ParticleList) {
  if (isTargetOccluderOff(props)) return false;
  // (the grid of a list with templates is made of theirs)
  return (
    props.occluder === 'compute' ||
    ParticleDensityGrid.get(particles) !== undefined ||
    ParticleNesting.hasTemplates(particles)
  );
}

/** `getParticleTargetSignatures` per target mapping, with what it was computed from */
const signaturesCache = new WeakMap<
  ReadonlyMap<number, ParticleTarget>,
  { groups: unknown; graphics: unknown; key: string; signatures: ObjectSignature[] }
>();

function computeParticleTargetSignatures(
  props: ParticleTargetRepresentationProps,
  ctx: SignatureContext,
  particles: ParticleList,
  groups: ReturnType<typeof getParticleTargetGroups>,
): ObjectSignature[] {
  const targetMapping = particles.targetMapping!;
  const listLevels = new Map<ListColoring, ListLevel | undefined>();
  const listLevel = (c: ListColoring) => {
    if (!listLevels.has(c)) listLevels.set(c, createListLevel(particles, c));
    return listLevels.get(c);
  };
  const targetProps = createParticleTargetPropsProvider(props);
  const uniformSize = ctx.size.types.length === 1 && ctx.size.types[0] === 'uniform';
  // with colors by vertex no surface's levels are made on the GPU, a volume's isosurface is a mesh
  const isByVertex = ctx.color.types.some((t) => /vertex/i.test(t));
  // per geometry type: the signatures, the objects (a target each), their particles, and those of the least and the most
  const byType = new Map<
    string,
    {
      signatures: ObjectSignature[];
      objects: number;
      instances: number;
      least: number;
      most: number;
      isResident?: boolean;
    }
  >();
  // a target's signatures by what they are made from (its props, one object per kind and quality, its geometry choice,
  // sizes and defines): the yeast cell's 5,639 targets a few, not a visual's values each (300 ms); added once
  const memo = new Map<ParticleTargetProps, Map<string, ObjectSignature[]>>();
  const added = new Set<ObjectSignature[]>();
  for (let g = 0; g < groups.targetIds.length; g++) {
    const target = targetMapping.get(groups.targetIds[g]);
    const count = OrderedSet.size(groups.sets[g]);
    if (!target || count === 0) continue;
    const baseProps = targetProps(target);
    // marking is per particle (see `createTargetVisual`)
    const tProps = {
      ...baseProps,
      instanceGranularity: true,
      ...(target.kind === 'volume' && isByVertex ? { tryUseGpu: false } : {}),
    } as ParticleTargetProps;
    const choice = getTargetGeometryChoice(target, tProps, ctx.graphics);
    const size: SignatureContext['size'] =
      choice === 'volume-dot-spheres' || choice === 'volume-dot-mesh'
        ? { types: ['uniform'] }
        : choice === 'structure-spheres'
          ? { types: [uniformSize ? 'uniform' : 'group'] }
          : ctx.size;
    // surfaces keep varying groups where flat interpolation is supported (those made on the GPU have none), a shape's
    // mesh as it is
    const geometryDefines: SignatureDefines | undefined =
      choice === 'volume-isosurface' ||
      choice === 'blob-surface' ||
      choice === 'gaussian-surface' ||
      choice === 'molecular-surface'
        ? getSurfaceSignatureDefines(tProps, ctx.graphics)
        : target.kind === 'shape' && target.shape.geometry.kind === 'mesh'
          ? { dVaryingGroup: [(target.shape.geometry as Mesh).varyingGroup.ref.value] }
          : // a sites target's impostors from its quantized sites, their second color (by its data)
            target.kind === 'sites' && choice === 'structure-spheres'
            ? getSitesSignatureDefines(target.sites, tProps as unknown as SiteColorProps, ctx.graphics)
            : target.kind === 'structure' && choice === 'structure-spheres'
              ? getStructureSignatureDefines(tProps as unknown as SiteColorProps)
              : undefined;
    const levelProps = tProps as unknown as Partial<ColorLevelsProps>;
    const colorLevels = getColorLevelsDefines(
      choice === 'cartoon' || choice === 'cartoon-mesh'
        ? 'cartoon'
        : choice === 'structure-spheres'
          ? 'spheres'
          : choice === 'structure-mesh' ||
              (target.kind === 'shape' && target.shape.geometry.kind === 'mesh') ||
              /^(gaussian|molecular)-surface/.test(choice)
            ? 'surface'
            : undefined,
      levelProps,
      !!geometryDefines?.dSites?.[0],
      listLevel,
    );
    const visualDefines = colorLevels
      ? { ...geometryDefines, ...colorLevels }
      : geometryDefines?.dSiteColor && getColorLevels(levelProps).length > 0
        ? { ...geometryDefines, dSiteColor: ['off'] }
        : geometryDefines;
    const utils = getTargetGeometryUtils(target, choice);
    const shapeKind = target.kind === 'shape' ? target.shape.geometry.kind : '';
    // a surface made on the GPU in levels (`createResidentSurfaceLevels`): drawn by class, culled there whatever its count
    const isResident =
      isGpuSurfaceChoice(choice) &&
      !isByVertex &&
      hasSurfaceTargetGpuLevels(tProps as { lodTolerance?: number; tryUseGpu?: boolean });
    const memoKey = `${choice}|${shapeKind}|${size.types.join()}|${visualDefines ? JSON.stringify(visualDefines) : ''}`;
    let byKey = memo.get(baseProps);
    if (!byKey) memo.set(baseProps, (byKey = new Map()));
    let signatures = byKey.get(memoKey);
    if (!signatures) {
      // placed by poses where the geometry is (`createTargetParticleTransform`): their instances read from storage on
      // WebGPU (`dInstanceStorage`)
      // (a cartoon's mesh takes its band by the instance, whatever `lodFadeBy`)
      const levelBand =
        choice !== 'cartoon-mesh' &&
        (isResident || isFarOnlyTarget(choice, tProps, ctx.graphics)) &&
        hasBandByPart(tProps);
      signatures = getGeometrySignatures(utils, tProps, { ...ctx, size }, visualDefines).map((s) => ({
        ...s,
        ...(isPosesGeometry(s.type) ? { instancePoses: true } : {}),
        ...(isResident ? { isoClasses: true } : {}),
        ...(levelBand ? { levelBand } : {}),
      }));
      byKey.set(memoKey, signatures);
    }
    for (const s of signatures) {
      let entry = byType.get(s.type);
      if (!entry) {
        entry = { signatures: [], objects: 0, instances: 0, least: Infinity, most: 0 };
        byType.set(s.type, entry);
      }
      if (!added.has(signatures)) entry.signatures.push(s);
    }
    added.add(signatures);
    const type = signatures[0]?.type;
    if (type) {
      const entry = byType.get(type)!;
      if (isResident) entry.isResident = true;
      entry.objects += 1;
      entry.instances += count;
      entry.least = Math.min(entry.least, count);
      entry.most = Math.max(entry.most, count);
    }
  }
  const out: ObjectSignature[] = [];
  const levels = getLodPixelLevelCount(props.lodPixelSize);
  const { minInstances } = InstanceStorageLimits;
  for (const [type, { signatures, objects, instances, least, most, isResident }] of byType) {
    const gpuCulling = (isResident && props.gpuCulling === 'auto') || getTargetGpuCulling(type, props.gpuCulling);
    const counts = { objects, instances, levels, graphics: ctx.graphics };
    for (const s of withMergedSignatures(signatures, { gpuCulling }, counts)) {
      // few instances are packed as rows, not read from storage (`InstanceStorageLimits`): by those of the object, a
      // target's or all the type's merged
      if (!s.instancePoses) out.push(s);
      else if (s.merged) out.push({ ...s, instancePoses: instances >= minInstances });
      else {
        if (most >= minInstances) out.push(s);
        if (least < minInstances) out.push({ ...s, instancePoses: false });
      }
    }
  }
  return uniqueSignatures(out);
}

/** Whether the levels of a target of `props` take their band's share by each part's distance (`hasLevelBandByPart`) */
function hasBandByPart(props: ParticleTargetProps) {
  const { lodFade, lodFadeBy } = props as { lodFade?: number; lodFadeBy?: LodFadeBy };
  return (lodFade ?? MeshLodFade) > 0 && (lodFadeBy ?? 'instance') !== 'instance';
}

/**
 * the params by the kinds of targets present (a bit each: structure, volume, shape), made once each: asked at every
 * resolve of a list's params (a tile set's, each step), a clone of the whole tree each time otherwise
 */
const ParticleTargetParamsByKinds = new Map<number, typeof ParticleTargetRepresentationParams>();

export function getParticleTargetParams(ctx: RepresentationContext, particles: ParticleList | undefined) {
  if (!particles?.targetMapping?.size) return ParticleTargetRepresentationParams;
  const kinds = getTargetKinds(particles.targetMapping);
  let params = ParticleTargetParamsByKinds.get(kinds);
  if (!params) {
    params = PD.clone(ParticleTargetRepresentationParams);
    if (!(kinds & 1)) params.structure.isHidden = true;
    if (!(kinds & 2)) params.volume.isHidden = true;
    if (!(kinds & 4)) params.shape.isHidden = true;
    ParticleTargetParamsByKinds.set(kinds, params);
  }
  return params;
}

/** per theme and slot list the theme made again for it (`getSlotsTheme`) */
const slotsThemes = new WeakMap<Theme, { list: ParticleList; theme: Theme }>();

/**
 * `theme` (a list's) made again for `list`, a slot list of its particles (`ParticleTileView.ofWhole`): its color
 * and size themes of the same props, read by the slot list's pages
 */
export function getSlotsTheme(theme: Theme, list: ParticleList): Theme {
  const kept = slotsThemes.get(theme);
  if (kept?.list === list) return kept.theme;
  const ctx = { particles: list };
  const next: Theme = {
    ...theme,
    color: theme.color.factory(ctx, theme.color.props),
    size: theme.size.factory(ctx, theme.size.props),
  };
  setColorThemeList(next.color, list);
  slotsThemes.set(theme, { list, theme: next });
  return next;
}

/** whether `list`'s templates are not all read (`Particle.DeferredParticles`: a pack opened by range) */
export function hasUnreadTemplates(list: ParticleList) {
  return ParticleNesting.hasTemplates(list) && getTemplates(list).some((t) => !!Particle.getDeferred(t));
}
