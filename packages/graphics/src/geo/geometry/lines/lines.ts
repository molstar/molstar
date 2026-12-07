/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { getDataWords } from '../center-group.js';
import { ValueCell } from '@molstar/core/util';
import { type Mat4, Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import { transformPositionArray, type GroupMapping, createGroupMapping } from '../../util.js';
import type { GeometryUtils } from '../geometry.js';
import { createColors } from '../color-data.js';
import { createMarkers } from '../marker-data.js';
import { createSizes } from '../size-data.js';
import { SizeUnitParam } from '../size-unit.js';
import { type TransformData, getInstanceRows } from '../transform-data.js';
import { LocationIterator, PositionLocation } from '../../util/location-iterator.js';
import { NullLocation } from '@molstar/model/model/location';
import type { LinesValues } from '@molstar/graphics/gl/renderable/lines';
import type { Mesh } from '../mesh/mesh.js';
import { LinesBuilder } from './lines-builder.js';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import {
  calculateInvariantBoundingSphere,
  calculateTransformBoundingSphere,
  createDataArray,
  type DataArray,
} from '@molstar/graphics/gl/renderable/util';
import { Sphere3D } from '@molstar/core/math/geometry';
import type { Theme } from '@molstar/graphics/theme/theme';
import type { Color } from '@molstar/core/util/color';
import { BaseGeometry, resolveInstanceGranularity } from '../base.js';
import { createEmptyLayersMember, createEmptyLayersShared } from '../empty-layers.js';
import { hashFnv32a } from '@molstar/core/data/util';
import { getAnimationParam, createAnimationValues, updateAnimationValues } from '../animation.js';
import type { ComputeContext } from '@molstar/graphics/gl/compute';
import type { ArenaAllocation } from '@molstar/graphics/gl/compute/marching-cubes/arena';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { GeometryRequest } from '../request.js';
import { ArenaSurface } from '../arena-surface.js';

/**
 * Floats per line of `Lines.lineData` (2 texels of `tLine`): start xyz and group, end xyz and whether the line continues
 * the one before (1: a strip's line after its first, starting where the line before ended)
 */
export const LineStride = 8;

/** Wide line */
export interface Lines {
  readonly kind: 'lines';

  /** Number of lines, an upper bound with `drawIndirect` */
  lineCount: number;

  /**
   * Per line (`LineStride` floats, the only copy; the shaders read it as `tLine`): start xyz and group, end xyz and
   * whether it continues the line before, as the lines of a strip after its first: its start corners then are the end
   * corners of the line before (a connected strip, drawn by `StripLinesBuilder`)
   */
  readonly lineData: ValueCell<DataArray<Float32Array>>;

  /** Bounding sphere of the lines */
  readonly boundingSphere: Sphere3D;
  /** Maps group ids to line indices times `LineStride` (offsets into `lineData`'s array) */
  readonly groupMapping: GroupMapping;

  /** The drawn vertices (6 per line) and the data vertices (2 per line) of `lineCount`, shared with the render values */
  readonly drawCountCell: ValueCell<number>;
  readonly vertexCountCell: ValueCell<number>;
  /**
   * The lines of an isosurface in pages of the vertex arena (WebGPU, `extractArenaIsosurface` `primitive`
   * `'lines'`), drawn from it where `arena.active`, `lineData` then empty; its surface is kept for the next extraction
   * and its pages returned by `Lines.destroy`
   */
  readonly arena: ArenaSurface;

  /** The render values' `meta`: the arena for what reads them without the geometry (`ArenaSurface.fromValues`) */
  readonly meta: {
    readonly arena: ArenaSurface;
    [k: string]: unknown;
  };

  setBoundingSphere(boundingSphere: Sphere3D): void;
  hasBoundingSphere(): boolean;
}

export namespace Lines {
  /** From the data of `lineCount` lines (`LineStride` floats each), kept as the geometry's array */
  export function create(lineData: Float32Array, lineCount: number, lines?: Lines): Lines {
    const data = createDataArray(lineCount * 2, 4, Float32Array, lineData);
    if (lines) {
      setLineCount(lines, lineCount);
      ValueCell.update(lines.lineData, data);
      // last of the vertex arena (before a switch to WebGL): of `lineData` now; the surface kept in the arena is
      // reused or returned by `destroy`
      lines.arena.deactivate();
      return lines;
    }
    return fromData(data, lineCount);
  }

  /**
   * The lines of an isosurface in the vertex arena of `compute` (see `extractArenaIsosurface`, `primitive`
   * `'lines'`), drawn indirectly; `lineCount` is an upper bound (for draws without the GPU count, e.g. multi-draw
   * lists), `lineData` empty
   */
  export function createFromArena(
    lineCount: number,
    groupCount: number,
    surface: ArenaAllocation,
    compute: ComputeContext,
    boundingSphere: Sphere3D,
    lines?: Lines,
  ): Lines {
    const out = lines ?? fromData(createDataArray(0, 4, Float32Array), lineCount);
    if (lines) {
      setLineCount(lines, lineCount);
      // last of `lineData` (before a switch from WebGL): dropped
      if (lines.lineData.ref.value.array.length > 0) {
        ValueCell.update(lines.lineData, createDataArray(0, 4, Float32Array, lines.lineData.ref.value.array));
      }
    }
    out.arena.bind(surface, compute, groupCount);
    out.setBoundingSphere(boundingSphere);
    return out;
  }

  /** Sets the line count (the upper bound of lines in the vertex arena) and the counts derived from it */
  export function setLineCount(lines: Lines, lineCount: number) {
    lines.lineCount = lineCount;
    ValueCell.updateIfChanged(lines.drawCountCell, lineCount * 2 * 3);
    ValueCell.updateIfChanged(lines.vertexCountCell, lineCount * 2);
  }

  /** Returns the pages of lines in the vertex arena */
  export function destroy(lines: Lines) {
    lines.arena.destroy();
  }

  export function createEmpty(lines?: Lines): Lines {
    return create(lines ? lines.lineData.ref.value.array : new Float32Array(0), 0, lines);
  }

  export function fromMesh(mesh: Mesh, lines?: Lines) {
    const vb = mesh.vertexBuffer.ref.value;
    const ib = mesh.indexBuffer.ref.value;
    const gb = mesh.groupBuffer.ref.value;

    const builder = LinesBuilder.create(mesh.triangleCount * 3, mesh.triangleCount / 10, lines);

    // TODO avoid duplicate lines
    for (let i = 0, il = mesh.triangleCount * 3; i < il; i += 3) {
      const i0 = ib[i],
        i1 = ib[i + 1],
        i2 = ib[i + 2];
      const x0 = vb[i0 * 3],
        y0 = vb[i0 * 3 + 1],
        z0 = vb[i0 * 3 + 2];
      const x1 = vb[i1 * 3],
        y1 = vb[i1 * 3 + 1],
        z1 = vb[i1 * 3 + 2];
      const x2 = vb[i2 * 3],
        y2 = vb[i2 * 3 + 1],
        z2 = vb[i2 * 3 + 2];
      builder.add(x0, y0, z0, x1, y1, z1, gb[i0]);
      builder.add(x0, y0, z0, x2, y2, z2, gb[i0]);
      builder.add(x1, y1, z1, x2, y2, z2, gb[i1]);
    }

    return builder.getLines();
  }

  function hashCode(lines: Lines) {
    return hashFnv32a([lines.lineCount, lines.lineData.ref.version]);
  }

  function fromData(data: DataArray<Float32Array>, lineCount: number): Lines {
    const boundingSphere = Sphere3D();
    let groupMapping: GroupMapping;

    let currentHash = -1;
    let currentGroup = -1;

    const arena = new ArenaSurface('lines');
    const lines: Lines = {
      kind: 'lines' as const,
      lineCount,
      lineData: ValueCell.create(data),
      drawCountCell: ValueCell.create(lineCount * 2 * 3),
      vertexCountCell: ValueCell.create(lineCount * 2),
      arena,
      meta: { arena },
      get boundingSphere() {
        // of lines in the vertex arena: as set (`setBoundingSphere`), their data not on the CPU
        if (arena.active.ref.value) return boundingSphere;
        const newHash = hashCode(lines);
        if (newHash !== currentHash) {
          const { array } = lines.lineData.ref.value;
          const count = lines.lineCount;
          const s = calculateInvariantBoundingSphere(array, count, 1, LineStride);
          const e = calculateInvariantBoundingSphere(array.subarray(4), count, 1, LineStride);

          Sphere3D.expandBySphere(boundingSphere, s, e);
          currentHash = newHash;
        }
        return boundingSphere;
      },
      get groupMapping() {
        if (lines.lineData.ref.version !== currentGroup) {
          // none of lines in the vertex arena (`lineData` empty)
          groupMapping = createGroupMapping(
            getDataWords(lines.lineData.ref.value.array),
            arena.active.ref.value ? 0 : lines.lineCount,
            LineStride,
            3,
          );
          currentGroup = lines.lineData.ref.version;
        }
        return groupMapping;
      },
      setBoundingSphere(sphere: Sphere3D) {
        Sphere3D.copy(boundingSphere, sphere);
        currentHash = hashCode(lines);
      },
      hasBoundingSphere() {
        return currentHash === hashCode(lines);
      },
    };
    return lines;
  }

  export function transform(lines: Lines, t: Mat4) {
    const data = lines.lineData.ref.value;
    transformPositionArray(t, data.array, 0, lines.lineCount, LineStride);
    transformPositionArray(t, data.array, 4, lines.lineCount, LineStride);
    ValueCell.update(lines.lineData, data);
  }

  //

  export const Params = {
    ...BaseGeometry.Params,
    sizeFactor: PD.Numeric(2, { min: 0, max: 10, step: 0.1 }),
    lineSizeUnit: SizeUnitParam('line'),
    animation: getAnimationParam(),
  };
  export type Params = typeof Params;

  /** The member cells that read props too (`createMemberValues`): by the instance granularity */
  const MemberPropKeys = ['uInstanceGranularity', 'markerType', 'tMarker'];

  export const Utils: GeometryUtils<Lines, Params> = {
    Params,
    createEmpty,
    createValues,
    createMemberValues,
    MemberPropKeys,
    createTemplateValues: (props) => ({ ...createPropValues(props), ...createEmptyLayersShared() }),
    createValuesSimple,
    updateValues,
    updateBoundingSphere,
    createRenderableState: BaseGeometry.createRenderableState,
    updateRenderableState: BaseGeometry.updateRenderableState,
    createPositionIterator,
    prepare,
    // drawn from the vertex arena of the previous context (a restore, a backend switch): extracted again on this one
    isCompatible: (lines, graphics) => lines.arena.isCompatible(graphics),
  };

  /**
   * The data vertices of lines in the vertex arena read back where the position iterator is used (see
   * `createPositionIterator`), once they are final
   */
  function prepare(lines: Lines, request: GeometryRequest, graphics: GraphicsContext | undefined) {
    if (!request.positions) return;
    return lines.arena.prepare(graphics, lines.lineCount * 6);
  }

  /**
   * per data vertex (2 per line, see `Geometry.getVertexCount`): the line's start, then its end; of lines in the
   * vertex arena from `arena.positions`, read back before (`prepare`, for a request with `positions`): without them,
   * and of the lines beyond the drawn ones, `NullLocation`
   */
  function createPositionIterator(lines: Lines, transform: TransformData): LocationIterator {
    const groupCount = lines.lineCount * 2;
    const instanceCount = transform.instanceCount.ref.value;
    const location = PositionLocation();
    const p = location.position;
    const d = lines.lineData.ref.value.array;
    const m = transform.aTransform.ref.value;
    // the instance's row: the grid stores them in its order (`getInstanceRows`)
    const rows = getInstanceRows(transform);
    const inArena = lines.arena.active.ref.value;
    const getLocation = (groupIndex: number, instanceIndex: number) => {
      let a = d;
      let o: number;
      if (inArena) {
        // looked up per call: the read back may follow the creation of the iterator (e.g. a new color theme)
        const data = lines.arena.positions?.vertices;
        if (!data || groupIndex * 4 >= data.length) return NullLocation;
        a = data;
        o = groupIndex * 4;
      } else {
        o = (groupIndex >> 1) * LineStride + (groupIndex & 1) * 4;
      }
      if (instanceIndex < 0) {
        Vec3.fromArray(p, a, o);
      } else {
        Vec3.transformMat4Offset(p, a, m, 0, o, (rows ? rows[instanceIndex] : instanceIndex) * 16);
      }
      return location;
    };
    return LocationIterator(groupCount, instanceCount, 1, getLocation);
  }

  function createValues(
    lines: Lines,
    transform: TransformData,
    locationIt: LocationIterator,
    theme: Theme,
    props: PD.Values<Params>,
  ): LinesValues {
    return {
      ...createMemberValues(lines, transform, locationIt, theme, props),
      ...createPropValues(props),
      ...createEmptyLayersShared(),
    } as LinesValues;
  }

  /**
   * The cells of `createValues` from the lines, their transform, locations and theme: a merged member's own
   * (the rest its visual's template's, `createPropValues` and the empty layers' shared cells); those reading props
   * too in `MemberPropKeys`
   */
  function createMemberValues(
    lines: Lines,
    transform: TransformData,
    locationIt: LocationIterator,
    theme: Theme,
    props: PD.Values<Params>,
  ) {
    const { instanceCount, groupCount } = locationIt;
    const positionIt = createPositionIterator(lines, transform);

    const color = createColors(locationIt, positionIt, theme.color);
    const size = createSizes(locationIt, positionIt, theme.size);
    const marker = resolveInstanceGranularity(props.instanceGranularity, groupCount, instanceCount)
      ? createMarkers(instanceCount, 'instance')
      : createMarkers(instanceCount * groupCount, 'groupInstance');

    const counts = { drawCount: lines.lineCount * 2 * 3, vertexCount: lines.lineCount * 2, groupCount, instanceCount };

    const invariantBoundingSphere = Sphere3D.clone(lines.boundingSphere);
    const boundingSphere = calculateTransformBoundingSphere(
      invariantBoundingSphere,
      transform.aTransform.ref.value,
      instanceCount,
      0,
    );

    return {
      tLine: lines.lineData,
      boundingSphere: ValueCell.create(boundingSphere),
      invariantBoundingSphere: ValueCell.create(invariantBoundingSphere),
      uInvariantBoundingSphere: ValueCell.create(Vec4.ofSphere(invariantBoundingSphere)),
      ...color,
      ...size,
      ...marker,
      ...createEmptyLayersMember(),
      ...transform,

      ...BaseGeometry.createCountValues(props, counts),
      drawCount: lines.drawCountCell,
      uVertexCount: lines.vertexCountCell,
      drawIndirect: lines.arena.drawIndirect,
      dIsoArena: lines.arena.active,
      sIsoTable: lines.arena.table,
      uIsoTableBase: lines.arena.tableBase,
      sIsoVertices: lines.arena.vertices,
      sIsoTriangles: lines.arena.triangles,
      meta: ValueCell.create(lines.meta),
    };
  }

  /** The cells of `createValues` from the props alone: a merged visual's template for its members */
  function createPropValues(props: PD.Values<Params>) {
    return {
      dGeometryType: ValueCell.create('lines'),
      ...BaseGeometry.createPropValues(props),
      uSizeFactor: ValueCell.create(props.sizeFactor),
      dLineSizeUnit: ValueCell.create(props.lineSizeUnit),
      uDoubleSided: ValueCell.create(true),
      dFlipSided: ValueCell.create(false),
      ...createAnimationValues(props.animation),
    };
  }

  function createValuesSimple(
    lines: Lines,
    props: Partial<PD.Values<Params>>,
    colorValue: Color,
    sizeValue: number,
    transform?: TransformData,
  ) {
    const s = BaseGeometry.createSimple(colorValue, sizeValue, transform);
    const p = { ...PD.getDefaultValues(Params), ...props };
    return createValues(lines, s.transform, s.locationIterator, s.theme, p);
  }

  function updateValues(values: LinesValues, props: PD.Values<Params>) {
    BaseGeometry.updateValues(values, props);
    ValueCell.updateIfChanged(values.uSizeFactor, props.sizeFactor);
    ValueCell.updateIfChanged(values.dLineSizeUnit, props.lineSizeUnit);
    updateAnimationValues(values, props.animation);
  }

  function updateBoundingSphere(values: LinesValues, lines: Lines) {
    const invariantBoundingSphere = Sphere3D.clone(lines.boundingSphere);
    const boundingSphere = calculateTransformBoundingSphere(
      invariantBoundingSphere,
      values.aTransform.ref.value,
      values.instanceCount.ref.value,
      0,
    );

    if (!Sphere3D.equals(boundingSphere, values.boundingSphere.ref.value)) {
      ValueCell.update(values.boundingSphere, boundingSphere);
    }
    if (!Sphere3D.equals(invariantBoundingSphere, values.invariantBoundingSphere.ref.value)) {
      ValueCell.update(values.invariantBoundingSphere, invariantBoundingSphere);
      ValueCell.update(
        values.uInvariantBoundingSphere,
        Vec4.fromSphere(values.uInvariantBoundingSphere.ref.value, invariantBoundingSphere),
      );
    }
  }
}
