/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { createTubeMesh } from '../../../geo/geometry/tubes/tube-mesh.js';
import { Mesh } from '../../../geo/geometry/mesh/mesh.js';
import { DefaultMeshLodLevels, type MeshLodLevel, setMeshLodLevels } from '../../../geo/geometry/mesh/mesh-levels.js';
import { SortedArray } from '@molstar/core/data/int';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ValueCell } from '@molstar/core/util';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { Sphere3D } from '@molstar/core/math/geometry';
import { type Structure, StructureElement, type Unit } from '@molstar/model/model/structure';
import { SecondaryStructureProvider } from '@molstar/model/props/computed/secondary-structure';
import type { Theme } from '@molstar/graphics/theme/theme';
import { Tubes, TubeStride } from '@molstar/graphics/geo/geometry/tubes/tubes';
import { writeTubeOctahedron } from '@molstar/graphics/geo/geometry/tubes/tube-octahedron';
import { calculateInvariantBoundingSphere } from '@molstar/graphics/gl/renderable/util';
import {
  TubeHidden,
  TubeFarShift,
  TubeFarStride,
  TubeRoundCaps,
  TubeShortSpan,
  TubeStraightEnd,
  TubeStraightStart,
  TubeLevelSegments,
  TubeLevels,
  getTubeLevel,
  getTubeListLevels,
  getTubeWidthScale,
  TubeProfile,
  TubeProfileTurned,
} from '@molstar/graphics/gl/quad-indices';
import { BaseGeometry } from '@molstar/graphics/geo/geometry/base';
import type { VisualContext } from '../../visual.js';
import { getQualityProps, type VisualUpdateState } from '../../util.js';
import { UnitsTubesParams, UnitsTubesVisual, type UnitsVisual } from '../units-visual.js';
import type { StructureGroup } from './util/common.js';
import { eachPolymerElement, getPolymerElementLoci, PolymerLocationIterator } from './util/polymer.js';
import {
  getPolymerFrameTension,
  getPolymerTraceFrames,
  PolymerFrameCap,
  PolymerFrameKind,
  type PolymerTraceFrames,
} from '@molstar/model/props/computed/polymer-trace/frames';
import {
  getPolymerTraceBoundingSphere,
  getPolymerTraceError,
  type PolymerTraceMeshProps,
  PolymerTraceMeshParams,
} from './polymer-trace-mesh.js';

// A polymer's trace drawn from its control points: a residue a control point (its unit's frames, `frames.ts`, with
// the profile and sizes of what it is of), the surface made in the vertex stage (a spline through the points, the
// profile swept along it), so it has no vertices of its own and a level of detail is a coarser grid of the same items
// (`Tubes`), chosen without a build: the finest by the quality, and from it on by the distance, an instance
// of a unit at one level (`lodTolerance`), or the finest for all. Its groups are the unit's polymer elements. Sizes are mixed between neighbors of a
// kind; where the kind changes a span is closed by a cap, a sheet's last an arrow.

export const PolymerTraceTubeParams = {
  ...UnitsTubesParams,
  sizeFactor: PD.Numeric(0.2, { min: 0, max: 10, step: 0.01 }),
  aspectRatio: PD.Numeric(5, { min: 0.1, max: 10, step: 0.1 }),
  arrowFactor: PD.Numeric(1.5, { min: 0, max: 3, step: 0.1 }, { description: 'Size factor for sheet arrows' }),
  tubularHelices: PolymerTraceMeshParams.tubularHelices,
  roundCap: PolymerTraceMeshParams.roundCap,
  helixProfile: PD.Select('elliptical', PD.arrayToOptions(['elliptical', 'rounded', 'square'] as const)),
  nucleicProfile: PD.Select('square', PD.arrayToOptions(['elliptical', 'rounded', 'square'] as const)),
  /**
   * the finest grid drawn with a custom quality (0 the finest, `TubeLevelSegments`; after the grids the far level's
   * strips; else by the quality's segments, `getTubeFinestLevel`): the one drawn, or with levels by the distance the
   * first of them
   */
  tubeLevel: PD.Numeric(
    0,
    { min: 0, max: TubeLevels, step: 1 },
    {
      ...BaseGeometry.CustomQualityParamInfo,
      description: `The finest grid drawn: 0 is 16 along a residue, 32 around; ${TubeLevels} the strips drawn far away.`,
    },
  ),
  linearSegments: PolymerTraceMeshParams.linearSegments,
  lodTolerance: PolymerTraceMeshParams.lodTolerance,
  lodFade: PolymerTraceMeshParams.lodFade,
};
export type PolymerTraceTubeParams = typeof PolymerTraceTubeParams;

/**
 * The finest grid drawn: `tubeLevel` with a custom quality, else by the quality's segments along a residue,
 * finer than a built trace's (`getTubeLevel`: medium and up 16/32, low 8/16, the lowest 2/4)
 */
export function getTubeFinestLevel(props: PD.Values<PolymerTraceTubeParams>) {
  return props.quality === 'custom' ? props.tubeLevel : getTubeLevel(props.linearSegments);
}

/**
 * How far (Å) a far level's strip is off the trace: a chord of `TubeFarStride` residues (a helix's turn: its radius;
 * a strand's or a coil's less), and a profile's width
 */
const TubeFarError = 5;

/**
 * How far (Å) the grids drawn by the distance after the finest are off the trace at most (`getTubeListLevels`),
 * ascending: the built trace's of their segments
 */
function getTubeLevelErrors(props: PD.Values<PolymerTraceTubeParams>) {
  const errors: number[] = [];
  const levels = getTubeListLevels(getTubeFinestLevel(props));
  for (let j = 1; j < levels.length; ++j) {
    // the far level's: a strip in place of its points' curve and profiles
    const error =
      levels[j] >= TubeLevels
        ? TubeFarError
        : getPolymerTraceError(
            props as unknown as PolymerTraceMeshProps,
            TubeLevelSegments[levels[j]][0],
            TubeLevelSegments[levels[j]][1],
          );
    errors.push(Math.max(error, errors[j - 2] ?? 0));
  }
  return errors;
}

/** The width scales of the grids drawn by the distance (`getTubeListLevels`, `getTubeWidthScale`), the finest's 1 */
function getTubeLevelScales(props: PD.Values<PolymerTraceTubeParams>) {
  const levels = getTubeListLevels(getTubeFinestLevel(props));
  return levels.map((p) => getTubeWidthScale(p, levels[0]));
}

/**
 * A chain of more points than a piece and a half is made in pieces (a merged visual's members), of `TubePiecePoints`
 * each: a piece small against the view of a long chain, many times the points held beyond its cuts
 */
export const TubePiecePoints = 256;
const TubePieceMinPoints = 1.5 * TubePiecePoints;
/** The points a piece holds beyond each of its cuts, for its end spans (not drawn, `TubeHidden`) */
const TubePieceOverlap = 2;

function getPolymerTraceTubePieces(unit: Unit, structure: Structure, props: PD.Values<PolymerTraceTubeParams>) {
  const { count } = getPolymerTraceFrames(unit, structure, props.tubularHelices);
  return count > TubePieceMinPoints ? Math.ceil(count / TubePiecePoints) : 1;
}

const point = Vec3();

/**
 * The control points `from` to `to` of `frames` into `data` from point `offset` on (`TubeStride` floats each): a
 * point's position, group (its index in the frames, or `group`: one for all, or a point's by its index), direction across, half width and height and
 * profile by what it is of (`getSize(i)` its size), its chain neighbors and caps, hidden outside `first` to `end`
 * (held for its neighbors); the points drawn added to `center`. Returns the largest half extent
 */
function writeTracePoints(
  data: Float32Array,
  offset: number,
  frames: PolymerTraceFrames,
  from: number,
  to: number,
  first: number,
  end: number,
  props: Pick<
    PD.Values<PolymerTraceTubeParams>,
    'sizeFactor' | 'aspectRatio' | 'arrowFactor' | 'helixProfile' | 'nucleicProfile'
  > & { roundCap?: boolean },
  center: Vec3,
  getSize: (i: number) => number,
  group: number | ((i: number) => number) = -1,
) {
  const { sizeFactor, aspectRatio, arrowFactor, helixProfile, nucleicProfile, roundCap } = props;
  const { positions, directions, kinds, caps, before, after } = frames;
  const words = new Int32Array(data.buffer, data.byteOffset, data.length);
  let count = 0;
  let maxSize = 0;
  // a point's index from its chain's first one drawn here (a piece's first: the piece before ends its strip there)
  let chainIndex = 0;
  // the last point a far strip ends at: the first held beyond the points drawn
  const farLast = Math.min(to - 1, end);
  for (let i = from; i < to; ++i) {
    const o = (offset + count) * TubeStride;
    chainIndex = before[i] === 0 || i === first ? 0 : chainIndex + 1;
    let farAhead = 0;
    while (farAhead < TubeFarStride && after[i + farAhead] >= 1 && i + farAhead < farLast) farAhead += 1;
    data[o] = positions[i * 3];
    data[o + 1] = positions[i * 3 + 1];
    data[o + 2] = positions[i * 3 + 2];
    // an integer (the group)
    words[o + 3] = typeof group === 'function' ? group(i) : group < 0 ? i : group;
    data[o + 4] = directions[i * 3];
    data[o + 5] = directions[i * 3 + 1];
    data[o + 6] = directions[i * 3 + 2];
    // half the width along the direction, half the height across: the built trace's by what the point is of
    const size = getSize(i) * sizeFactor;
    const kind = kinds[i];
    let w = size;
    let h = size;
    let profile: number = TubeProfile.elliptical;
    if (kind === PolymerFrameKind.Helix) {
      w = size * aspectRatio;
      profile = TubeProfile[helixProfile];
    } else if (kind === PolymerFrameKind.HelixTube) {
      // round, along the helix's axis
      w = h = size * aspectRatio * 1.5;
    } else if (kind === PolymerFrameKind.Sheet) {
      w = size * aspectRatio;
      profile = TubeProfile.square;
    } else if (kind === PolymerFrameKind.Nucleic) {
      // wide across the direction
      w = size * aspectRatio;
      profile = TubeProfile[nucleicProfile] + TubeProfileTurned;
    } else if (kind === PolymerFrameKind.Coarse) {
      w = h = (size * aspectRatio) / 2;
    }
    data[o + 7] = w;
    data[o + 8] = h;
    // an arrow is closed at both ends: its start is wider than the ring before it
    const arrow = (caps[i] & PolymerFrameCap.arrow) !== 0 && arrowFactor > 0;
    const startCap = arrow || (caps[i] & PolymerFrameCap.start) !== 0;
    // and so is the span before it: its end ring is not the arrow's first (an open end is no solid's: its inside
    // would be capped as cut, `solidInterior`)
    const beforeArrow =
      arrowFactor > 0 && after[i] >= 1 && i + 1 < frames.count && (caps[i + 1] & PolymerFrameCap.arrow) !== 0;
    const endCap = arrow || beforeArrow || (caps[i] & PolymerFrameCap.end) !== 0;
    const hidden = i < first || i >= end;
    const tube = kind === PolymerFrameKind.HelixTube;
    data[o + 9] =
      before[i] |
      (after[i] << 2) |
      (startCap ? 16 : 0) |
      (endCap ? 32 : 0) |
      (profile << 6) |
      (hidden ? TubeHidden : 0) |
      // a tubular helix's ends
      (roundCap && kind === PolymerFrameKind.HelixTube ? TubeRoundCaps : 0) |
      // straight along its axis beyond its first and last point, whatever the chain goes on with (as the built
      // trace: the iterator's points of a helix's first and last residues); a helix of one point as it is
      (tube && startCap && after[i] >= 1 && kinds[i + 1] === kind && (caps[i + 1] & PolymerFrameCap.start) === 0
        ? TubeStraightStart
        : 0) |
      (tube && endCap && before[i] >= 1 && kinds[i - 1] === kind && (caps[i - 1] & PolymerFrameCap.end) === 0
        ? TubeStraightEnd
        : 0) |
      // a nucleotide's span from nearer the one before (the built trace's shift)
      (kind === PolymerFrameKind.Nucleic ? TubeShortSpan : 0) |
      // its place in the chain, for the far level's strips
      ((chainIndex % TubeFarStride) << TubeFarShift) |
      (farAhead << (TubeFarShift + 2));
    if (!hidden) Vec3.add(center, center, Vec3.set(point, data[o], data[o + 1], data[o + 2]));
    data[o + 10] = arrow ? arrowFactor : 0;
    data[o + 11] = getPolymerFrameTension(kind);
    if (w > maxSize) maxSize = w;
    if (h > maxSize) maxSize = h;
    count += 1;
  }
  return maxSize;
}

/**
 * The traces of all of `structure`'s units as one tube (a particle target's: drawn at its copies, a copy at the level
 * of its distance), every point of `size`, its group its element's index in the structure (its units' elements one
 * after the other: what a pick on a copy names, as a target's spheres and surfaces do); none where it has no polymer
 */
export function createStructurePolymerTraceTube(
  structure: Structure,
  size: number,
  props: PD.Values<PolymerTraceTubeParams>,
  tubes?: Tubes,
  farStart?: (reach: number) => number,
) {
  const frames = structure.units.map((unit) => getPolymerTraceFrames(unit, structure, props.tubularHelices));
  const groups: ((i: number) => number)[] = [];
  let offset = 0;
  for (const unit of structure.units) {
    const { elements, polymerElements } = unit;
    const first = offset;
    groups.push((i) => first + SortedArray.indexOf(elements, polymerElements[i]));
    offset += elements.length;
  }
  return createFramesPolymerTraceTube(frames, size, props, tubes, groups, farStart);
}

/**
 * `frames` (their chains' ends in them: each drawn as it is) as one tube, every point of `size`, its group its index
 * in them all or by `groups` (a frames' points' own); none without points. Nothing of a structure: frames kept apart
 * from one (a particle target's sites') are drawn by it. Never in pieces, of any count of points: a copy of a
 * particle target is small in a view (its pieces culled or at levels apart to no gain), a piece holds the target's
 * instances again, and a page store's member is one geometry. With `farStart` (Å a pixel covers, by how far the tube
 * reaches from its middle) its octahedron the first point and, with levels, the coarsest of them from there on
 */
export function createFramesPolymerTraceTube(
  frames: readonly PolymerTraceFrames[],
  size: number,
  props: PD.Values<PolymerTraceTubeParams>,
  tubes?: Tubes,
  groups?: readonly ((i: number) => number)[],
  farStart?: (reach: number) => number,
) {
  let total = 0;
  for (const f of frames) total += f.count;
  if (total === 0) return Tubes.createEmpty(tubes);
  const lead = farStart ? 1 : 0;
  const data = new Float32Array((total + lead) * TubeStride);
  const center = Vec3();
  let maxSize = 0;
  // the frames' points one after the other: `g` a frames' first
  let g = 0;
  for (let k = 0; k < frames.length; ++k) {
    const f = frames[k];
    const first0 = g;
    const group = groups?.[k] ?? ((i: number) => first0 + i);
    const n = f.count;
    if (n > 0)
      maxSize = Math.max(
        maxSize,
        writeTracePoints(data, lead + g, f, 0, n, 0, n, props, center, () => size, group),
      );
    g += n;
  }
  const { center: middle, radius } = calculateInvariantBoundingSphere(
    data.subarray(lead * TubeStride),
    total,
    1,
    TubeStride,
  );
  let reach = radius + maxSize * Math.SQRT2;
  let start: number | undefined;
  if (farStart) {
    start = farStart(reach);
    const words = new Int32Array(data.buffer, data.byteOffset, data.length);
    const octahedron = writeTubeOctahedron(data, total, TubeStride, words[TubeStride + 3], start);
    reach = Math.max(reach, Vec3.distance(middle, octahedron.center) + octahedron.reach);
  }
  const tube = Tubes.create(data, total + lead, tubes, !!farStart);
  tube.setBoundingSphere(Sphere3D.create(middle, reach));
  return Tubes.setLevels(
    tube,
    getTubeLevelErrors(props),
    props.lodTolerance,
    props.lodFade,
    getTubeLevelScales(props),
    start,
  );
}

/**
 * The surface of `tubes` (a tube of `props`) as a mesh, for a backend that draws no tubes: what the vertex stage makes
 * of its points (`createTubeMesh`), from one grid coarser than the tube's finest (a tube's grid costs no vertices, a
 * mesh's does: the built trace's quality, `getTubeLevel`), and with `lodTolerance` the coarser grids after it as the
 * mesh's levels (`setMeshLodLevels`: `DefaultMeshLodLevels` at most, no far level). Its groups are the points'
 */
export function createPolymerTraceTubeMesh(tubes: Tubes, props: PD.Values<PolymerTraceTubeParams>, mesh?: Mesh) {
  const data = tubes.pointData.ref.value.array;
  const first = Math.min(getTubeFinestLevel(props) + 1, TubeLevels - 1);
  const at = (level: number, existing?: Mesh) => {
    const m = createTubeMesh(data, tubes.pointCount, level);
    return Mesh.create(m.vertices, m.indices, m.normals, m.groups, m.vertexCount, m.triangleCount, existing);
  };
  const finest = at(first, mesh);
  finest.setBoundingSphere(tubes.boundingSphere);
  const coarser: MeshLodLevel[] = [];
  if (props.lodTolerance > 0) {
    for (let level = first + 1; level < TubeLevels && coarser.length < DefaultMeshLodLevels - 1; ++level) {
      const [linear, radial] = TubeLevelSegments[level];
      const error = getPolymerTraceError(props as unknown as PolymerTraceMeshProps, linear, radial);
      coarser.push({
        mesh: at(level),
        error: Math.max(error, coarser[coarser.length - 1]?.error ?? 0),
        // two around: a strip back to back
        flat: radial === 2,
      });
    }
  }
  return setMeshLodLevels(finest, coarser, props.lodTolerance > 0 ? props.lodTolerance : undefined, props.lodFade);
}

/**
 * `props` with the finest grid the visual of a structure draws as a custom quality's: at automatic quality and with
 * levels by the distance a medium structure's, whatever the size. Why: a finer grid costs no build and no memory, and is
 * drawn up close alone (the built trace's likewise, `UnitsMeshLevels.refine`)
 */
function withFinestLevel(props: PD.Values<PolymerTraceTubeParams>): PD.Values<PolymerTraceTubeParams> {
  if (props.quality !== 'auto' || !(props.lodTolerance > 0)) return props;
  const level = getTubeLevel(getQualityProps({ quality: 'medium' }).linearSegments);
  return level < getTubeFinestLevel(props) ? { ...props, quality: 'custom', tubeLevel: level } : props;
}

function createPolymerTraceTube(
  ctx: VisualContext,
  unit: Unit,
  structure: Structure,
  theme: Theme,
  given: PD.Values<PolymerTraceTubeParams>,
  tubes?: Tubes,
  _finest?: number,
  piece?: number,
) {
  // the vertex stage that makes the surface is WebGPU's
  if (ctx.graphics && ctx.graphics.capabilities.backend !== 'webgpu') return Tubes.createEmpty(tubes);

  const props = withFinestLevel(given);
  const frames = getPolymerTraceFrames(unit, structure, props.tubularHelices);
  if (frames.count === 0) return Tubes.createEmpty(tubes);
  // a piece: its points and those beyond its cuts (held for its end spans, not drawn)
  const first = piece === undefined ? 0 : piece * TubePiecePoints;
  const end = piece === undefined ? frames.count : Math.min(frames.count, first + TubePiecePoints);
  const from = Math.max(0, first - TubePieceOverlap);
  const to = Math.min(frames.count, end + TubePieceOverlap);
  if (to <= from) return Tubes.createEmpty(tubes);
  const data = new Float32Array((to - from) * TubeStride);
  const location = StructureElement.Location.create(structure, unit);
  const center = Vec3();
  const maxSize = writeTracePoints(data, 0, frames, from, to, first, end, props, center, (i) => {
    location.element = unit.polymerElements[i];
    return theme.size.size(location);
  });
  const count = to - from;

  const tube = Tubes.create(data, count, tubes);
  if (piece === undefined) {
    // the built trace's: a camera fitted to it, and layers handing over by it, alike
    tube.setBoundingSphere(getPolymerTraceBoundingSphere(unit, structure, theme, props));
  } else {
    // a piece's: about its own points' middle, to the points beyond its cuts (its end spans reach halfway to them)
    Vec3.scale(center, center, 1 / (end - first));
    let radiusSq = 0;
    const near = Math.max(from, first - 1);
    for (let i = near, il = Math.min(to, end + 1); i < il; ++i) {
      const o = (i - from) * TubeStride;
      radiusSq = Math.max(radiusSq, Vec3.squaredDistance(center, Vec3.set(point, data[o], data[o + 1], data[o + 2])));
    }
    tube.setBoundingSphere(Sphere3D.create(center, Math.sqrt(radiusSq) + maxSize * Math.SQRT2));
  }
  return Tubes.setLevels(tube, getTubeLevelErrors(props), props.lodTolerance, props.lodFade, getTubeLevelScales(props));
}

export function PolymerTraceTubeVisual(materialId: number): UnitsVisual<PolymerTraceTubeParams> {
  return UnitsTubesVisual<PolymerTraceTubeParams>(
    {
      defaultProps: PD.getDefaultValues(PolymerTraceTubeParams),
      createGeometry: createPolymerTraceTube,
      pieces: getPolymerTraceTubePieces,
      createLocationIterator: (structureGroup: StructureGroup) =>
        PolymerLocationIterator.fromGroup(structureGroup, { asSecondary: true }),
      getLoci: getPolymerElementLoci,
      eachLocation: eachPolymerElement,
      setUpdateState: (
        state: VisualUpdateState,
        newProps: PD.Values<PolymerTraceTubeParams>,
        currentProps: PD.Values<PolymerTraceTubeParams>,
        newTheme: Theme,
        currentTheme: Theme,
        newStructureGroup: StructureGroup,
      ) => {
        // the sizes and profiles are the control points' data; the levels' ranges by the tolerance and the sizes
        state.createGeometry =
          newProps.sizeFactor !== currentProps.sizeFactor ||
          newProps.aspectRatio !== currentProps.aspectRatio ||
          newProps.arrowFactor !== currentProps.arrowFactor ||
          newProps.tubularHelices !== currentProps.tubularHelices ||
          newProps.roundCap !== currentProps.roundCap ||
          newProps.helixProfile !== currentProps.helixProfile ||
          newProps.nucleicProfile !== currentProps.nucleicProfile ||
          newProps.lodTolerance !== currentProps.lodTolerance ||
          (newProps.lodTolerance > 0 && newProps.lodFade !== currentProps.lodFade) ||
          (newProps.lodTolerance > 0 &&
            getTubeFinestLevel(withFinestLevel(newProps)) !== getTubeFinestLevel(withFinestLevel(currentProps))) ||
          newTheme.size !== currentTheme.size;
        const secondaryStructureHash = SecondaryStructureProvider.get(newStructureGroup.structure).version;
        if ((state.info.secondaryStructureHash as number) !== secondaryStructureHash) {
          if (state.info.secondaryStructureHash !== undefined) state.createGeometry = true;
          state.info.secondaryStructureHash = secondaryStructureHash;
        }
      },
      initUpdateState: (
        state: VisualUpdateState,
        _newProps: PD.Values<PolymerTraceTubeParams>,
        _newTheme: Theme,
        newStructureGroup: StructureGroup,
      ) => {
        state.info.secondaryStructureHash = SecondaryStructureProvider.get(newStructureGroup.structure).version;
      },
      processValues: (values, _geometry, props) => {
        const v = values as unknown as { itemLevel: ValueCell<number>; drawCount: ValueCell<number> };
        const finest = getTubeFinestLevel(withFinestLevel(props));
        if (v.itemLevel.ref.value !== finest) {
          ValueCell.update(v.itemLevel, finest);
          // the draws recorded are of the level before: its count told again (the same)
          ValueCell.update(v.drawCount, v.drawCount.ref.value);
        }
      },
    },
    materialId,
  );
}
