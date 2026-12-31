/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { MeshLodFade } from '@molstar/graphics/geo/geometry/mesh/mesh-levels';
import type { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { ValueCell } from '@molstar/core/util';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Geometry } from '@molstar/graphics/geo/geometry/geometry';
import { Tubes } from '@molstar/graphics/geo/geometry/tubes/tubes';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { getTubeLevel, getTubePatterns, TubeLevels } from '@molstar/graphics/gl/quad-indices';
import type { Structure } from '@molstar/model/model/structure';
import { SecondaryStructureProvider } from '@molstar/model/props/computed/secondary-structure';
import type { VisualContext } from '../../../visual.js';
import { canDrawPolymerTraceTube } from '../../../structure/visual/polymer-trace.js';
import {
  createFramesPolymerTraceTube,
  createStructurePolymerTraceTube,
  createPolymerTraceTubeMesh,
  getTracePointCount,
  getTubeMeshGrids,
  PolymerTraceTubeParams,
} from '../../../structure/visual/polymer-trace-tube.js';
import { getPolymerTraceFrames, type PolymerTraceFrames } from '@molstar/model/props/computed/polymer-trace/frames';
import { dropTargetFarLevel, FarOctahedronPixels, setFarLevels } from './surface-levels.js';
import { ParticleSiteTrace } from '@molstar/model/model/particles/particle-list';

// A structure target as a cartoon: its polymers' traces one tube drawn from control points (`Tubes`: no vertices of
// its own, 48 B a residue once a target), a copy at the grid of its distance (`lodTolerance`) by the culls, from the
// grid of the target's quality on, then strips, then one octahedron of the target (`tube-octahedron.ts`). A sites target (no residues) by the trace kept with its sites (`ParticleSites.trace`,
// its frames as they are drawn), where it has one. Where the backend does not draw tubes, and for sites without a
// trace, the target is drawn as spacefill.

/** The subset of the targets' structure props a cartoon reads */
export interface CartoonTargetProps {
  type: string;
  linearSegments?: number;
  lodTolerance: number;
  lodFade?: number;
  /** the MiB a grid's shared indices of the target's points may be (`getCartoonTargetFinest`); 0 or none: any */
  lodMemory?: number;
  /** the pixels a target's reach covers where its octahedron takes over (`FarOctahedronPixels` without) */
  lodFarPixels?: number;
}

/** Where a target's octahedron starts (Å a pixel covers) by its reach, as a surface's (`getTargetFarStart`) */
const getCartoonFarStart = (props: CartoonTargetProps) => (reach: number) =>
  reach / Math.max(props.lodFarPixels ?? FarOctahedronPixels, 1);

export function cartoonTargetUseTubes(props: { type: string }, graphics: GraphicsContext | undefined) {
  return props.type === 'cartoon' && canDrawPolymerTraceTube(graphics);
}

/**
 * How a target asked for as a cartoon is drawn, where it has a trace (a structure's, sites' kept one): as a tube, or on
 * a backend that draws none as the tube's surface in a mesh (`createPolymerTraceTubeMesh`); none: not a cartoon
 */
export function getCartoonTargetChoice(
  target: { kind: string; sites?: { trace?: unknown } },
  props: { type: string },
  graphics: GraphicsContext | undefined,
): 'cartoon' | 'cartoon-mesh' | undefined {
  if (props.type !== 'cartoon' || !(target.kind === 'structure' || target.sites?.trace)) return undefined;
  return canDrawPolymerTraceTube(graphics) ? 'cartoon' : 'cartoon-mesh';
}

/**
 * Where a cartoon's levels in a mesh start (`getTubeMeshGrids`; Å a pixel covers), the finest's 0 first, the last its
 * far level (the coarsest grid, the same for every target): one alone where its quality is that grid, or without levels
 */
export function getCartoonMeshStarts(props: CartoonTargetProps) {
  return getTubeMeshGrids(getTraceProps(props)).map((grid) => grid.error / props.lodTolerance || 0);
}

/**
 * What of a cartoon's levels a mesh is of: its far level alone, standing in before its start (`setFarLevels`), or those
 * from one on (`getCartoonMeshStarts`) without the far one. None: all of them
 */
export type CartoonMeshPart = 'far' | number;

/** A cartoon target's geometry by its `choice` (`getCartoonTargetChoice`): the tube, or its surface in a mesh */
export async function createCartoonTarget(
  ctx: VisualContext,
  target: { kind: string; structure?: Structure; sites?: { trace?: ParticleSiteTrace } },
  props: CartoonTargetProps,
  choice: 'cartoon' | 'cartoon-mesh',
  existing?: Geometry,
  part?: CartoonMeshPart,
): Promise<Geometry> {
  const asMesh = choice === 'cartoon-mesh';
  const tubes = existing?.kind === 'tubes' ? (existing as Tubes) : undefined;
  const tube = target.structure
    ? await createCartoonTargetGeometry(ctx, target.structure, props, tubes, !asMesh)
    : createCartoonSitesTargetGeometry(target.sites!.trace!, props, tubes, !asMesh);
  if (!asMesh) return tube;
  const before = existing?.kind === 'mesh' ? (existing as Mesh) : undefined;
  const traceProps = getTraceProps(props);
  const starts = getCartoonMeshStarts(props);
  const far = starts.length - 1;
  let mesh: Mesh;
  if (part === undefined || far === 0) {
    mesh = createPolymerTraceTubeMesh(tube, traceProps, before);
  } else if (part === 'far') {
    mesh = createPolymerTraceTubeMesh(tube, traceProps, before, far);
    const { flat } = getTubeMeshGrids(traceProps)[far];
    setFarLevels(mesh, starts[far], props.lodTolerance, true, traceProps, flat);
  } else {
    mesh = createPolymerTraceTubeMesh(tube, traceProps, before, Math.min(part, far - 1), far);
    ValueCell.update(mesh.lodLevels, Object.assign(mesh.lodLevels.ref.value, { own: true }));
    dropTargetFarLevel(mesh);
  }
  cartoonMeshes.add(mesh);
  return mesh;
}

const cartoonMeshes = new WeakSet<object>();

/** Whether `geometry` is a cartoon target's: its tube, or the tube's surface in a mesh (`createCartoonTarget`) */
export function isCartoonTargetGeometry(geometry: Geometry) {
  return geometry.kind === 'tubes' || cartoonMeshes.has(geometry);
}

/**
 * The finest grid a target is drawn at: by its quality's segments along a residue (`getTubeLevel`), and of `points`
 * (the target's trace's: one geometry, one draw) the first grid from it on whose indices of as many are within
 * `lodMemory` (a grid's shared indices are of the largest geometry drawn by it, 13 KB a point at the finest: a few
 * targets of long chains would set them for all). Decided here, with the geometry: its levels' ranges are from the
 * grid on, and targets of another grid are merged apart
 */
export function getCartoonTargetFinest(props: CartoonTargetProps, points = 0) {
  let finest = getTubeLevel(props.linearSegments ?? 8);
  const bytes = (props.lodMemory ?? 0) * 1024 * 1024;
  if (bytes > 0 && points > 0) {
    const patterns = getTubePatterns();
    while (finest < TubeLevels - 1 && points * patterns[finest].pattern.length * 4 > bytes) finest += 1;
  }
  return finest;
}

/** The points a target's trace is drawn by (a structure's by its frames, its secondary structure attached) */
function getCartoonTargetPoints(target: { structure?: Structure; trace?: ParticleSiteTrace }) {
  const { structure, trace } = target;
  let count = trace ? getTracePointCount(trace) : 0;
  if (structure)
    for (const unit of structure.units) count += getTracePointCount(getPolymerTraceFrames(unit, structure));
  return count;
}

const DefaultTraceProps = PD.getDefaultValues(PolymerTraceTubeParams);

/** A uniform size's trace (the cartoon's own default): a target's sizes are its particles', not its residues' */
const TraceSize = 1;

/**
 * The tube of `structure`'s traces, by its secondary structure (attached here: a target's structure is no
 * representation's with custom properties ensured)
 */
export async function createCartoonTargetGeometry(
  ctx: VisualContext,
  structure: Structure,
  props: CartoonTargetProps,
  existing?: Tubes,
  octahedron = true,
): Promise<Tubes> {
  await SecondaryStructureProvider.attach({ runtime: ctx.runtime, assetManager: new DefaultAssetManager() }, structure);
  const points = getCartoonTargetPoints({ structure });
  return createStructurePolymerTraceTube(
    structure,
    TraceSize,
    getTraceProps(props, points),
    existing,
    octahedron ? getCartoonFarStart(props) : undefined,
  );
}

function getTraceProps(props: CartoonTargetProps, points = 0): PD.Values<PolymerTraceTubeParams> {
  return {
    ...DefaultTraceProps,
    quality: 'custom',
    tubeLevel: getCartoonTargetFinest(props, points),
    lodTolerance: props.lodTolerance,
    lodFade: props.lodFade ?? MeshLodFade,
  };
}

/** The tube of a sites target's `trace` (its frames as they are drawn: `ParticleSites.trace`) */
export function createCartoonSitesTargetGeometry(
  trace: ParticleSiteTrace,
  props: CartoonTargetProps,
  existing?: Tubes,
  octahedron = true,
) {
  // a trace's kinds as drawn and its caps are the frames' (`ParticleSiteTrace.Kind`, `Cap`: the same values)
  const frames: PolymerTraceFrames = { ...trace, kinds: ParticleSiteTrace.getShapes(trace) };
  return createFramesPolymerTraceTube(
    [frames],
    TraceSize,
    getTraceProps(props, getCartoonTargetPoints({ trace })),
    existing,
    undefined,
    octahedron ? getCartoonFarStart(props) : undefined,
  );
}

export function cartoonTargetGeometryPropsChanged(oldProps: CartoonTargetProps, newProps: CartoonTargetProps) {
  // the levels' ranges are from the finest grid on
  return (
    oldProps.lodTolerance !== newProps.lodTolerance ||
    (newProps.lodTolerance > 0 &&
      (oldProps.lodFade !== newProps.lodFade ||
        getCartoonTargetFinest(oldProps) !== getCartoonTargetFinest(newProps) ||
        (oldProps.lodMemory ?? 0) !== (newProps.lodMemory ?? 0) ||
        oldProps.lodFarPixels !== newProps.lodFarPixels))
  );
}

/** The finest grid of `props` into the values of a target's tube (the grid drawn, or the first of its levels) */
export function setCartoonTargetLevel(geometry: Geometry, props: CartoonTargetProps, values: object) {
  if (geometry.kind !== 'tubes') return;
  const v = values as { itemLevel: ValueCell<number>; drawCount: ValueCell<number> };
  // its trace's points, as its levels were made by: not its octahedron's
  const { pointCount, octahedron } = geometry as Tubes;
  const finest = getCartoonTargetFinest(props, pointCount - (octahedron ? 1 : 0));
  if (v.itemLevel.ref.value !== finest) {
    ValueCell.update(v.itemLevel, finest);
    // the draws recorded are of the level before: its count told again (the same)
    ValueCell.update(v.drawCount, v.drawCount.ref.value);
  }
}
