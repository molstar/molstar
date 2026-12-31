/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { VisualContext } from '../../visual.js';
import { Unit, type Structure } from '@molstar/model/model/structure';
import type { Theme } from '@molstar/graphics/theme/theme';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { MeshBuilder } from '@molstar/graphics/geo/geometry/mesh/mesh-builder';
import {
  createCurveSegmentState,
  PolymerTraceIterator,
  interpolateCurveSegment,
  interpolateSizes,
  PolymerLocationIterator,
  getPolymerElementLoci,
  eachPolymerElement,
  HelixTension,
  NucleicShift,
  StandardShift,
  StandardTension,
  OverhangFactor,
} from './util/polymer.js';
import { isNucleic, SecondaryStructureType } from '@molstar/model/model/structure/model/types';
import { addSheet } from '@molstar/graphics/geo/geometry/mesh/builder/sheet';
import { addTube } from '@molstar/graphics/geo/geometry/mesh/builder/tube';
import { UnitsMeshParams, type UnitsVisual, UnitsMeshVisual, type UnitsMeshLevels } from '../units-visual.js';
import { DefaultMeshLodLevels } from '@molstar/graphics/geo/geometry/mesh/mesh-levels';
import type { VisualUpdateState } from '../../util.js';
import { SecondaryStructureProvider } from '@molstar/model/props/computed/secondary-structure';
import { addRibbon } from '@molstar/graphics/geo/geometry/mesh/builder/ribbon';
import { addSphere } from '@molstar/graphics/geo/geometry/mesh/builder/sphere';
import { lerp } from '@molstar/core/math/interpolate';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { BaseGeometry } from '@molstar/graphics/geo/geometry/base';
import { getQualityProps } from '../../util.js';
import { Sphere3D } from '@molstar/core/math/geometry';
import type { StructureGroup } from './util/common.js';

export const PolymerTraceMeshParams = {
  sizeFactor: PD.Numeric(0.2, { min: 0, max: 10, step: 0.01 }),
  aspectRatio: PD.Numeric(5, { min: 0.1, max: 10, step: 0.1 }),
  arrowFactor: PD.Numeric(1.5, { min: 0, max: 3, step: 0.1 }, { description: 'Size factor for sheet arrows' }),
  tubularHelices: PD.Boolean(false, { description: 'Draw alpha helices as tubes' }),
  roundCap: PD.Boolean(false, { description: 'Draw round caps on tubular alpha helices' }),
  helixProfile: PD.Select('elliptical', PD.arrayToOptions(['elliptical', 'rounded', 'square'] as const), {
    description: 'Protein helix trace profile',
  }),
  nucleicProfile: PD.Select('square', PD.arrayToOptions(['elliptical', 'rounded', 'square'] as const), {
    description: 'Nucleic strand trace profile',
  }),
  detail: PD.Numeric(0, { min: 0, max: 3, step: 1 }, BaseGeometry.CustomQualityParamInfo),
  linearSegments: PD.Numeric(8, { min: 1, max: 48, step: 1 }, BaseGeometry.CustomQualityParamInfo),
  radialSegments: PD.Numeric(16, { min: 2, max: 56, step: 2 }, BaseGeometry.CustomQualityParamInfo),
  lodTolerance: PD.Numeric(
    4,
    { min: 0, max: 8, step: 0.5 },
    {
      description:
        'Coarser levels of detail, each drawn from the distance where it is off by at most this many pixels. 0: none.',
    },
  ),
  lodFade: PD.Numeric(
    0,
    { min: 0, max: 0.5, step: 0.01 },
    {
      description:
        "Levels of detail: the share of a level's start before it over which a chain is drawn at both levels, each fragment by one (a dither). 0: levels switch.",
      hideIf: (p: { lodTolerance: number }) => !p.lodTolerance,
    },
  ),
  lodOnDemand: PD.Boolean(true, {
    description:
      'With levels of detail of a built mesh (not drawn from control points): only the coarsest is made at load, a finer one of a chain when a view first wants it. Of a large structure and chains drawn as one object; a view shows the coarser level until the finer one is made. Off: every level at load.',
  }),
  lodMemory: PD.Numeric(
    128,
    { min: 0, max: 8192, step: 16 },
    {
      description:
        'With levels of detail made on demand: the MiB of geometry kept for finer levels than the coarsest. Over it, levels no view drew for a while are let go, the longest unused first; what a view draws is kept whatever it takes. 0: all kept.',
    },
  ),
};
export const DefaultPolymerTraceMeshProps = PD.getDefaultValues(PolymerTraceMeshParams);
export type PolymerTraceMeshProps = typeof DefaultPolymerTraceMeshProps;

const tmpV1 = Vec3();

/**
 * A unit's trace's bounding sphere, one rule for the built mesh and the tube (`geometry.md §5`): the unit's, out by the
 * size factor, or farther to where the trace is drawn, out by the widest profile there (an arrow's corner, a tubular
 * helix). `include` its points, and its spans' ends where the unit cuts a chain: they are beyond the unit's atoms
 */
export function createPolymerTraceSphere(
  unit: Unit,
  props: Pick<PolymerTraceMeshProps, 'sizeFactor' | 'aspectRatio' | 'arrowFactor' | 'tubularHelices'>,
) {
  const { sizeFactor, aspectRatio, arrowFactor, tubularHelices } = props;
  const isCoarse = Unit.isCoarse(unit);
  const sphere = Sphere3D.expand(Sphere3D(), unit.boundary.sphere, sizeFactor);
  // of a size of 1: to a profile's corner, by its half width and height, and how far it goes on past a chain's end
  const round = isCoarse ? aspectRatio / 2 : tubularHelices ? aspectRatio * 1.5 : 0;
  const wide = isCoarse ? 0 : Math.hypot(1, Math.max(1, aspectRatio * Math.max(1, arrowFactor)));
  const corner = sizeFactor * Math.max(wide, round * Math.SQRT2);
  const past = sizeFactor * OverhangFactor * (isCoarse ? aspectRatio / 2 : 1);
  return {
    sphere,
    /** `point` of the trace, of `size`; whether a chain ends there */
    include(point: Vec3, size: number, isChainEnd: boolean) {
      const reach = Vec3.distance(sphere.center, point) + size * (isChainEnd ? corner + past : corner);
      if (reach > sphere.radius) sphere.radius = reach;
    },
  };
}

export function createPolymerTraceMesh(
  ctx: VisualContext,
  unit: Unit,
  structure: Structure,
  theme: Theme,
  props: PolymerTraceMeshProps,
  mesh?: Mesh,
) {
  const { polymerElements } = unit;
  const polymerElementCount = polymerElements.length;

  if (!polymerElementCount) return Mesh.createEmpty(mesh);
  const {
    sizeFactor,
    detail,
    linearSegments,
    radialSegments,
    aspectRatio,
    arrowFactor,
    tubularHelices,
    roundCap,
    helixProfile,
    nucleicProfile,
  } = props;

  const vertexCount =
    linearSegments * radialSegments * polymerElementCount + (radialSegments + 1) * polymerElementCount * 2;
  const builderState = MeshBuilder.createState(vertexCount, vertexCount / 10, mesh);

  const isCoarse = Unit.isCoarse(unit);
  const bounds = createPolymerTraceSphere(unit, props);
  const state = createCurveSegmentState(linearSegments);
  const { curvePoints, normalVectors, binormalVectors, widthValues, heightValues } = state;

  let i = 0;
  const polymerTraceIt = PolymerTraceIterator(unit, structure, {
    ignoreSecondaryStructure: false,
    useHelixOrientation: tubularHelices,
  });
  while (polymerTraceIt.hasNext) {
    const v = polymerTraceIt.move();
    builderState.currentGroup = i;

    const isNucleicType = isNucleic(v.moleculeType);
    const isSheet = SecondaryStructureType.is(v.secStrucType, SecondaryStructureType.Flag.Beta);
    const isHelix = SecondaryStructureType.is(v.secStrucType, SecondaryStructureType.Flag.Helix);
    const tension = isHelix && !tubularHelices ? HelixTension : StandardTension;
    const shift = isNucleicType ? NucleicShift : StandardShift;

    interpolateCurveSegment(state, v, tension, shift);

    const s0 = theme.size.size(v.centerPrev);
    const s1 = theme.size.size(v.center);
    const s2 = theme.size.size(v.centerNext);
    bounds.include(v.p2, s1, v.initial || v.final);
    if (!v.initial && !v.closedStart && polymerElements[i - 1] !== v.centerPrev.element) {
      bounds.include(Vec3.fromArray(tmpV1, curvePoints, 0), lerp(s0, s1, shift), false);
    }
    if (!v.final && !v.closedEnd && polymerElements[i + 1] !== v.centerNext.element) {
      bounds.include(Vec3.fromArray(tmpV1, curvePoints, linearSegments * 3), lerp(s1, s2, shift), false);
    }

    let w0 = s0 * sizeFactor;
    let w1 = s1 * sizeFactor;
    let w2 = s2 * sizeFactor;
    if (isCoarse) {
      w0 *= aspectRatio / 2;
      w1 *= aspectRatio / 2;
      w2 *= aspectRatio / 2;
    }

    // (not where a cyclic polymer closes)
    const startCap = v.secStrucFirst || v.initial || (v.first && !v.closedStart);
    const endCap = v.secStrucLast || v.final || (v.last && !v.closedEnd);
    const hasRoundCap = isHelix && tubularHelices && roundCap;

    let segmentCount = linearSegments;
    let offset = 0;
    if (v.initial) {
      segmentCount = Math.max(Math.round(linearSegments * shift), 1);
      offset = linearSegments - segmentCount;
      curvePoints.copyWithin(0, offset * 3);
      binormalVectors.copyWithin(0, offset * 3);
      normalVectors.copyWithin(0, offset * 3);
      Vec3.fromArray(tmpV1, curvePoints, 3);
      Vec3.normalize(tmpV1, Vec3.sub(tmpV1, v.p2, tmpV1));
      Vec3.scaleAndAdd(tmpV1, v.p2, tmpV1, w1 * OverhangFactor);
      Vec3.toArray(tmpV1, curvePoints, 0);
    } else if (v.final) {
      segmentCount = Math.max(Math.round(linearSegments * (1 - shift)), 1);
      Vec3.fromArray(tmpV1, curvePoints, segmentCount * 3 - 3);
      Vec3.normalize(tmpV1, Vec3.sub(tmpV1, v.p2, tmpV1));
      Vec3.scaleAndAdd(tmpV1, v.p2, tmpV1, w1 * OverhangFactor);
      Vec3.toArray(tmpV1, curvePoints, segmentCount * 3);
    }

    if (v.initial === true && v.final === true) {
      addSphere(builderState, v.p2, w1 * 2, detail);
    } else if (isSheet) {
      const h0 = w0 * aspectRatio;
      const h1 = w1 * aspectRatio;
      const h2 = w2 * aspectRatio;
      const arrowHeight = v.secStrucLast ? h1 * arrowFactor : 0;

      interpolateSizes(state, w0, w1, w2, h0, h1, h2, shift, offset);

      if (radialSegments === 2) {
        addRibbon(
          builderState,
          curvePoints,
          normalVectors,
          binormalVectors,
          segmentCount,
          widthValues,
          heightValues,
          arrowHeight,
        );
      } else {
        addSheet(
          builderState,
          curvePoints,
          normalVectors,
          binormalVectors,
          segmentCount,
          widthValues,
          heightValues,
          arrowHeight,
          startCap,
          endCap,
        );
      }
    } else {
      let h0: number, h1: number, h2: number;
      if (isHelix) {
        if (tubularHelices) {
          w0 *= aspectRatio * 1.5;
          w1 *= aspectRatio * 1.5;
          w2 *= aspectRatio * 1.5;

          h0 = w0;
          h1 = w1;
          h2 = w2;
        } else {
          h0 = w0 * aspectRatio;
          h1 = w1 * aspectRatio;
          h2 = w2 * aspectRatio;
        }
      } else if (isNucleicType) {
        h0 = w0 * aspectRatio;
        h1 = w1 * aspectRatio;
        h2 = w2 * aspectRatio;
      } else {
        h0 = w0;
        h1 = w1;
        h2 = w2;
      }

      interpolateSizes(state, w0, w1, w2, h0, h1, h2, shift, offset);

      const [normals, binormals] = isNucleicType ? [binormalVectors, normalVectors] : [normalVectors, binormalVectors];
      if (isNucleicType) {
        // TODO: find a cleaner way to swap normal and binormal for nucleic types
        for (let i = 0, il = normals.length; i < il; i++) normals[i] *= -1;
      }

      const profile = isNucleicType ? nucleicProfile : helixProfile;

      if (radialSegments === 2) {
        if (isNucleicType) {
          addRibbon(builderState, curvePoints, normals, binormals, segmentCount, heightValues, widthValues, 0);
        } else {
          addRibbon(builderState, curvePoints, normals, binormals, segmentCount, widthValues, heightValues, 0);
        }
      } else if (radialSegments === 4) {
        addSheet(
          builderState,
          curvePoints,
          normals,
          binormals,
          segmentCount,
          widthValues,
          heightValues,
          0,
          startCap,
          endCap,
        );
      } else if (h1 === w1) {
        addTube(
          builderState,
          curvePoints,
          normals,
          binormals,
          segmentCount,
          radialSegments,
          widthValues,
          heightValues,
          startCap,
          endCap,
          'elliptical',
          hasRoundCap,
        );
      } else if (profile === 'square') {
        addSheet(
          builderState,
          curvePoints,
          normals,
          binormals,
          segmentCount,
          widthValues,
          heightValues,
          0,
          startCap,
          endCap,
        );
      } else {
        addTube(
          builderState,
          curvePoints,
          normals,
          binormals,
          segmentCount,
          radialSegments,
          widthValues,
          heightValues,
          startCap,
          endCap,
          profile,
        );
      }
    }

    ++i;
  }

  const m = MeshBuilder.getMesh(builderState);

  m.setBoundingSphere(bounds.sphere);

  return m;
}

/** The segments of level `level` (0: the props') of a trace: halved a level, the radial ones nested (even) */
export function getPolymerTraceLevelSegments(props: PolymerTraceMeshProps, level: number) {
  if (level === 0) return { linearSegments: props.linearSegments, radialSegments: props.radialSegments };
  const f = 2 ** level;
  return {
    linearSegments: Math.max(1, Math.round(props.linearSegments / f)),
    radialSegments: Math.max(2, 2 * Math.round(props.radialSegments / (2 * f))),
  };
}

/**
 * How far (Å) a trace of `linearSegments` and `radialSegments` is off a fine one's surface at most, for a size theme of
 * 1: its curve cut to chords (a helix's turn at one segment a residue: 1 Å) and its profile's corners (by the profile's
 * half width). Fitted to the largest distances measured both ways between builds of 1 to 9 linear and 2 to 18 radial
 * segments and ones of 8/16 and 18/36 (helices, sheets, tubular helices, twice the size), a quarter over them
 */
export function getPolymerTraceError(props: PolymerTraceMeshProps, linearSegments: number, radialSegments: number) {
  const chord = linearSegments > 1 ? 0.35 / linearSegments : 1;
  const profile = (props.sizeFactor * props.aspectRatio * 1.03) / radialSegments ** 0.58;
  return 1.25 * (chord + profile);
}

const PolymerTraceLevels: UnitsMeshLevels<PolymerTraceParams> = {
  errors: (props) => {
    const errors: number[] = [];
    for (let level = 1; level < DefaultMeshLodLevels; ++level) {
      const { linearSegments, radialSegments } = getPolymerTraceLevelSegments(props, level);
      errors.push(getPolymerTraceError(props, linearSegments, radialSegments));
    }
    // ascending (a level of the segments of the one before has its error)
    for (let i = 1; i < errors.length; ++i) errors[i] = Math.max(errors[i], errors[i - 1]);
    return errors;
  },
  create: (ctx, unit, structure, theme, props, level) =>
    createPolymerTraceMesh(ctx, unit, structure, theme, { ...props, ...getPolymerTraceLevelSegments(props, level) }),
  // of two radial segments: ribbons, and tubes of two sides back to back
  flat: (props, level) => getPolymerTraceLevelSegments(props, level).radialSegments === 2,
  // up close as a structure of a medium quality's size
  refine: (props) => {
    const { linearSegments, radialSegments } = getQualityProps({ quality: 'medium' });
    if (props.linearSegments >= linearSegments && props.radialSegments >= radialSegments) return;
    const refined = {
      ...props,
      linearSegments: Math.max(props.linearSegments, linearSegments),
      radialSegments: Math.max(props.radialSegments, radialSegments),
    };
    // the coarsest of no fewer triangles
    const cost = props.linearSegments * props.radialSegments;
    let afforded = DefaultMeshLodLevels - 1;
    for (; afforded > 0; --afforded) {
      const s = getPolymerTraceLevelSegments(refined, afforded);
      if (s.linearSegments * s.radialSegments >= cost) break;
    }
    return { props: refined, afforded };
  },
};

export const PolymerTraceMeshVisualParams = {
  ...UnitsMeshParams,
  ...PolymerTraceMeshParams,
};
export type PolymerTraceMeshVisualParams = typeof PolymerTraceMeshVisualParams;
type PolymerTraceParams = PolymerTraceMeshVisualParams;

/** A polymer's trace as a built mesh (`PolymerTraceVisual` chooses it or the trace drawn from control points) */
export function PolymerTraceMeshVisual(materialId: number): UnitsVisual<PolymerTraceParams> {
  return UnitsMeshVisual<PolymerTraceParams>(
    {
      defaultProps: PD.getDefaultValues(PolymerTraceMeshVisualParams),
      createGeometry: createPolymerTraceMesh,
      levels: PolymerTraceLevels,
      createLocationIterator: (structureGroup: StructureGroup) =>
        PolymerLocationIterator.fromGroup(structureGroup, { asSecondary: true }),
      getLoci: getPolymerElementLoci,
      eachLocation: eachPolymerElement,
      setUpdateState: (
        state: VisualUpdateState,
        newProps: PD.Values<PolymerTraceParams>,
        currentProps: PD.Values<PolymerTraceParams>,
        newTheme: Theme,
        currentTheme: Theme,
        newStructureGroup: StructureGroup,
        currentStructureGroup: StructureGroup,
      ) => {
        state.createGeometry =
          newProps.sizeFactor !== currentProps.sizeFactor ||
          newProps.tubularHelices !== currentProps.tubularHelices ||
          newProps.roundCap !== currentProps.roundCap ||
          newProps.detail !== currentProps.detail ||
          newProps.linearSegments !== currentProps.linearSegments ||
          newProps.radialSegments !== currentProps.radialSegments ||
          newProps.aspectRatio !== currentProps.aspectRatio ||
          newProps.arrowFactor !== currentProps.arrowFactor ||
          newProps.helixProfile !== currentProps.helixProfile ||
          newProps.nucleicProfile !== currentProps.nucleicProfile;

        const secondaryStructureHash = SecondaryStructureProvider.get(newStructureGroup.structure).version;
        if ((state.info.secondaryStructureHash as number) !== secondaryStructureHash) {
          if (state.info.secondaryStructureHash !== undefined) state.createGeometry = true;
          state.info.secondaryStructureHash = secondaryStructureHash;
        }
      },
      initUpdateState: (
        state: VisualUpdateState,
        newProps: PD.Values<PolymerTraceParams>,
        newTheme: Theme,
        newStructureGroup: StructureGroup,
      ) => {
        const secondaryStructureHash = SecondaryStructureProvider.get(newStructureGroup.structure).version;
        state.info.secondaryStructureHash = secondaryStructureHash;
      },
    },
    materialId,
  );
}
