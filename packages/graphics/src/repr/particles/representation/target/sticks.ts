/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { ParticleSites as Sites } from '@molstar/model/model/particles/particle-list';
import type { ParticleTarget } from '@molstar/model/model/particles/particle-list';
import {
  getParticlePackedSiteBonds,
  getParticleSiteBonds,
  prepareParticlePackedSiteBonds,
  prepareParticleSiteBonds,
  releaseParticleSiteBonds,
} from '@molstar/model/model/particles/particle-site-bonds';
import {
  forEachParticlePackedBond,
  type ParticlePackedBonds,
} from '@molstar/model/model/particles/particle-packed-bonds';
import { type Structure, Unit } from '@molstar/model/model/structure';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { Scheduler } from '@molstar/core/task';
import { now } from '@molstar/core/util/now';
import { ValueCell } from '@molstar/core/util/value-cell';
import { Cylinders, type CylinderSites, CylinderStride } from '@molstar/graphics/geo/geometry/cylinders/cylinders';
import { Spheres } from '@molstar/graphics/geo/geometry/spheres/spheres';
import { MaxSiteTypes, packSiteTypes } from '@molstar/graphics/gl/renderable/site-color';
import {
  createPackedBondsData,
  getPackedBondsCompute,
  preparePackedBonds,
} from '@molstar/graphics/gl/compute/packed-bonds';
import type { ComputeContext } from '@molstar/graphics/gl/compute';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { DataArray } from '@molstar/graphics/gl/renderable/util';
import {
  getLodPixelLevelsValue,
  getLodSticksLevelsValue,
  type LodBare,
  type LodLevelsValue,
} from '@molstar/graphics/geo/geometry/lod-levels';
import type { ParticleTargetProps } from './params.js';
import { getSitesBoundary } from './sites.js';

/** A ball & stick target's props of its sticks alone (`createTargetSticks`), its balls an object of their own */
export const TargetSticks = 'targetSticks';

export function isTargetSticks(props: ParticleTargetProps) {
  return !!(props as { [TargetSticks]?: boolean })[TargetSticks];
}

type SticksProps = { stickMinPixels: number; sticksUntil: number; lodPixelSize?: number; tryUseImpostor?: boolean };

/** Where the sticks end (as a level's range does): with the finest level of the balls, `Infinity` without levels */
export function getSticksEnd(props: SticksProps) {
  // meshes of balls have no levels: drawn with their sticks at any distance
  return (props.lodPixelSize ?? 0) > 0 && props.tryUseImpostor !== false ? props.sticksUntil : Infinity;
}

type SiteColor = { name: string; params: { radius: number[] } };
const sticksProps = new WeakMap<ParticleTargetProps, ParticleTargetProps>();

/** The props of the sticks of a ball & stick target of `props` (its balls'), the same for the same ones */
export function getTargetSticksProps(props: ParticleTargetProps) {
  let p = sticksProps.get(props);
  if (!p) {
    const { siteColor, stickSize } = props as unknown as { siteColor?: SiteColor; stickSize: number };
    p = {
      ...props,
      [TargetSticks]: true,
      // a clip ghost is of the balls' coarsest level, without sticks
      clipGhost: false,
      // the element colors where the balls have them (`radius` on screen: a stick's, thinner)
      ...(siteColor?.name === 'element'
        ? {
            siteColor: {
              ...siteColor,
              params: { ...siteColor.params, radius: siteColor.params.radius.map((r) => r * stickSize) },
            },
          }
        : undefined),
    } as unknown as ParticleTargetProps;
    sticksProps.set(props, p);
  }
  return p;
}

/**
 * The bytes of the sticks of `renderObject`: its cylinders and their bonds kept (`getParticleSiteBonds`), or between
 * sites two of them a cylinder and the sites themselves
 */
export function getSticksBytes(renderObject: { readonly values: object }) {
  const { drawCount, dCylinderSites, tSite } = renderObject.values as {
    drawCount: ValueCell<number>;
    dCylinderSites?: ValueCell<boolean>;
    tSite?: ValueCell<DataArray<Int16Array>>;
  };
  if (dCylinderSites?.ref.value) return (drawCount.ref.value / 6) * 8 + tSite!.ref.value.count * 8;
  return (drawCount.ref.value / 6) * (CylinderStride * 4 + 8);
}

/**
 * The sticks of `target` made by `make` (`createTargetSticks`), its bonds found (where its pack has none) and their
 * cylinders filled (where not unpacked on the GPU) before, in turns: frames are drawn between
 */
export async function withPreparedSticks<T>(
  target: ParticleTarget,
  graphics: GraphicsContext | undefined,
  make: () => Promise<T>,
): Promise<T> {
  if (target.kind !== 'sites') return make();
  const compute = getSitesCompute(target.sites, graphics);
  if (compute) {
    await Promise.all([prepareParticlePackedSiteBonds(target.sites), preparePackedBonds(compute)]);
    return make();
  }
  await prepareParticleSiteBonds(target.sites);
  const data = await prepareSitesSticks(target.sites);
  filled.add(data);
  try {
    return await make();
  } finally {
    filled.delete(data);
  }
}

/** The bonds of `target` let go with its sticks */
export function releaseTargetSticks(target: ParticleTarget | undefined) {
  if (target?.kind !== 'sites') return;
  releaseParticleSiteBonds(target.sites);
  sticksOf.delete(target.sites);
}

/** How a target's balls are without sticks (`LodBare`), by those made */
export function getBallsBare(sticks: { has(target: number): boolean; get(target: number): unknown }, target: number) {
  return !sticks.has(target) ? true : sticks.get(target) ? false : 'whole';
}

/** The balls' levels `value` (of `LodLevelsValue.balls`) with the finest as `bare` says */
export function getBallsLevels(value: LodLevelsValue, bare: LodBare): LodLevelsValue {
  const { pixelSize, sizeFactor, radius, dimension, base, strideStep, balls, ballsUntil } = value;
  const next = getLodPixelLevelsValue(Math.round(value[0][2] / 6), pixelSize!, sizeFactor!, radius, base, dimension, {
    strideStep,
    balls,
    ballsUntil,
    bare,
  });
  return Object.assign(next, { fade: value.fade });
}

/** The bonds of a structure by its elements' serial index: within its units and between them, each once */
function getStructureBonds(structure: Structure) {
  const { cumulativeUnitElementCount: first } = structure.serialMapping;
  const a: number[] = [];
  const b: number[] = [];
  structure.units.forEach((unit, u) => {
    if (!Unit.isAtomic(unit)) return;
    const { edgeCount, a: ea, b: eb } = unit.bonds;
    for (let i = 0; i < edgeCount * 2; ++i) {
      if (ea[i] >= eb[i]) continue;
      a.push(first[u] + ea[i]);
      b.push(first[u] + eb[i]);
    }
  });
  for (const e of structure.interUnitBonds.edges) {
    const i = first[structure.unitIndexMap.get(e.unitA)] + e.indexA;
    const j = first[structure.unitIndexMap.get(e.unitB)] + e.indexB;
    if (i >= j) continue;
    a.push(i);
    b.push(j);
  }
  return { count: a.length, a, b };
}

/** the cylinders of bonds, as long as something draws them (or `filled` holds them): taken again where made again */
const cylindersOf = new WeakMap<object, WeakRef<Float32Array>>();
/** those filled in turns, held till their geometry is made */
const filled = new Set<Float32Array>();

/**
 * The sticks of a target's bonds, a cylinder a bond: its start of the group of the one atom, its end of the other's
 * (`Cylinders.secondGroup`), as thick as the smaller of the two balls' share of it,
 * never thinner than some pixels (`LodLevelsValue.minPixels`). Between balls drawn from quantized sites by the types of
 * the two (`Cylinders.siteTypes`): the balls' tables of sizes and colors, not an entry an atom; with compute their bonds
 * unpacked on the GPU and their ends read there of the sites (`Cylinders.fromSites`), else cylinders filled here.
 * Drawn to the end of the balls' finest level (`getSticksEnd`)
 */
export function createTargetSticks(
  target: Extract<ParticleTarget, { kind: 'structure' | 'sites' }>,
  props: ParticleTargetProps,
  graphics: GraphicsContext | undefined,
  existing?: Cylinders,
): Cylinders {
  const isSites = target.kind === 'sites';
  const compute = isSites ? getSitesCompute(target.sites, graphics) : undefined;
  if (compute && isSites) {
    const data = getSitesCylinders(target.sites, compute);
    // none where there are none: not searched again
    if (data.cylinders.count > 0) {
      const sticks = Cylinders.fromSites(data, existing);
      setSticksLevels(sticks.lodLevels, sticks.cylinderCount, props as unknown as SticksProps);
      sticks.setBoundingSphere(getSitesBoundary(target.sites).sphere);
      return sticks;
    }
  }
  const bonds = compute ? NoBonds : isSites ? getParticleSiteBonds(target.sites) : getStructureBonds(target.structure);
  const { count } = bonds;
  const data = isSites ? getSitesSticks(target.sites, bonds) : getStructureSticks(target.structure, bonds);
  // as they are where only props changed
  const sticks =
    existing && !existing.sites && existing.cylinderData.ref.value.array === data
      ? existing
      : Cylinders.create(data, count, existing);
  ValueCell.updateIfChanged(sticks.secondGroup, true);
  ValueCell.updateIfChanged(
    sticks.siteTypes,
    isSites && hasSiteTypes(target.sites) && Spheres.isSitesSupported(graphics),
  );
  setSticksLevels(sticks.lodLevels, count, props as unknown as SticksProps);
  if (count > 0)
    sticks.setBoundingSphere(isSites ? getSitesBoundary(target.sites).sphere : target.structure.boundary.sphere);
  return sticks;
}

const hasSiteTypes = (sites: Sites) => !!sites.quantized && sites.quantized.typeRadii.length <= MaxSiteTypes;

/** what unpacks the bonds of `sites` where `graphics` draws sticks between them (their centers quantized) */
function getSitesCompute(sites: Sites, graphics: GraphicsContext | undefined) {
  return hasSiteTypes(sites) && Spheres.isSitesSupported(graphics) ? getPackedBondsCompute(graphics) : undefined;
}

/** the sticks between sites, the same as long as they are kept: not written again where only props changed */
const sticksOf = new WeakMap<Sites, CylinderSites>();

function getSitesCylinders(sites: Sites, compute: ComputeContext): CylinderSites {
  let data = sticksOf.get(sites);
  if (data?.cylinders.gpu?.compute !== compute) {
    data = {
      cylinders: createPackedBondsData(compute, sites.count, getParticlePackedSiteBonds(sites)),
      sites: sites.quantized!,
      siteCount: sites.count,
      getData: () => getPackedSitesSticks(sites, getParticlePackedSiteBonds(sites)),
    };
    sticksOf.set(sites, data);
  }
  return data!;
}

type Bonds = { readonly count: number; readonly a: ArrayLike<number>; readonly b: ArrayLike<number> };
const NoBonds: Bonds = { count: 0, a: [], b: [] };

/** the cylinders of `bonds` as the GPU draws them: in their order, from the lower site (`Cylinders.expandSites`) */
function getPackedSitesSticks(sites: Sites, bonds: ParticlePackedBonds) {
  const data = new Float32Array(bonds.count * CylinderStride);
  const words = new Int32Array(data.buffer);
  const { data: q, origin, scale, typeRadii } = sites.quantized!;
  forEachParticlePackedBond(sites.count, bonds, (i, s, e) => {
    const o = i * CylinderStride;
    for (let c = 0; c < 3; ++c) {
      data[o + c] = origin[c] + q[s * 4 + c] * scale;
      data[o + 4 + c] = origin[c] + q[e * 4 + c] * scale;
    }
    words[o + 3] = s;
    const st = q[s * 4 + 3] & 0xffff;
    const et = q[e * 4 + 3] & 0xffff;
    setStick(data, o, e);
    data[o + 7] = Math.min(1, typeRadii[et] / typeRadii[st]);
    data[o + 11] = packSiteTypes(st, et);
  });
  return data;
}

function getSitesSticks(sites: Sites, bonds: Bonds) {
  let data = cylindersOf.get(bonds)?.deref();
  if (!data) {
    data = new Float32Array(bonds.count * CylinderStride);
    fillSitesSticks(data, sites, bonds, 0, bonds.count);
    cylindersOf.set(bonds, new WeakRef(data));
  }
  return data;
}

/** how many sticks are filled between two looks at the clock */
const StepSticks = 32768;

/** the cylinders of `sites`' bonds: those drawn, else filled in turns */
async function prepareSitesSticks(sites: Sites, turnMs = 15) {
  const bonds = getParticleSiteBonds(sites);
  const known = cylindersOf.get(bonds)?.deref();
  if (known) return known;
  const data = new Float32Array(bonds.count * CylinderStride);
  let since = now();
  for (let i = 0; i < bonds.count; i += StepSticks) {
    if (now() - since >= turnMs) {
      await Scheduler.immediatePromise();
      since = now();
    }
    fillSitesSticks(data, sites, bonds, i, Math.min(bonds.count, i + StepSticks));
  }
  cylindersOf.set(bonds, new WeakRef(data));
  return data;
}

/** The cylinders of `bonds` `[from, to)`: read from the arrays as they are, millions of them */
function fillSitesSticks(data: Float32Array, sites: Sites, { a, b }: Bonds, from: number, to: number) {
  const words = new Int32Array(data.buffer);
  const q = sites.quantized;
  const positions = q ? q.data : sites.positions;
  const step = q ? 4 : 3;
  const scale = q ? q.scale : 1;
  const ox = q ? q.origin[0] : 0;
  const oy = q ? q.origin[1] : 0;
  const oz = q ? q.origin[2] : 0;
  const types = q && hasSiteTypes(sites);
  const radii = q ? q.typeRadii : sites.radii;
  const getRadius = (i: number) => radii[q ? positions[i * 4 + 3] & 0xffff : i];
  for (let i = from, o = from * CylinderStride; i < to; ++i, o += CylinderStride) {
    // from the thinner: as thick as it by its size
    const first = getRadius(a[i]) <= getRadius(b[i]);
    const s = first ? a[i] : b[i];
    const e = first ? b[i] : a[i];
    const so = s * step;
    const eo = e * step;
    data[o] = ox + positions[so] * scale;
    data[o + 1] = oy + positions[so + 1] * scale;
    data[o + 2] = oz + positions[so + 2] * scale;
    words[o + 3] = s;
    data[o + 4] = ox + positions[eo] * scale;
    data[o + 5] = oy + positions[eo + 1] * scale;
    data[o + 6] = oz + positions[eo + 2] * scale;
    const st = q ? positions[so + 3] & 0xffff : s;
    const et = q ? positions[eo + 3] & 0xffff : e;
    setStick(data, o, e);
    if (types) data[o + 11] = packSiteTypes(st, et);
  }
}

/** of the stick at `o` what is alike for both kinds of targets, its end of group `end` */
function setStick(data: Float32Array, o: number, end: number) {
  data[o + 7] = 1;
  data[o + 8] = 3; // both ends closed: seen where drawn wider than the balls
  data[o + 9] = 2; // the theme's color
  data[o + 10] = end;
}

function getStructureSticks(structure: Structure, { count, a, b }: Bonds) {
  const { unitIndices, elementIndices } = structure.serialMapping;
  const data = new Float32Array(count * CylinderStride);
  const words = new Int32Array(data.buffer);
  const p = Vec3();
  const position = (i: number) => structure.units[unitIndices[i]].conformation.position(elementIndices[i], p);
  const radius = (i: number) => structure.units[unitIndices[i]].conformation.r(elementIndices[i]) || 1;
  for (let i = 0, o = 0; i < count; ++i, o += CylinderStride) {
    // from the thinner: as thick as it by its size
    const first = radius(a[i]) <= radius(b[i]);
    const s = first ? a[i] : b[i];
    const e = first ? b[i] : a[i];
    Vec3.toArray(position(s), data, o);
    words[o + 3] = s;
    Vec3.toArray(position(e), data, o + 4);
    setStick(data, o, e);
  }
  return data;
}

/** The one level of `count` sticks (`getSticksEnd`); none where they are drawn at any distance */
export function setSticksLevels(cell: ValueCell<LodLevelsValue>, count: number, props: SticksProps) {
  ValueCell.update(
    cell,
    getLodSticksLevelsValue(count, props.lodPixelSize ?? 0, props.stickMinPixels, getSticksEnd(props)),
  );
}
