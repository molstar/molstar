/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { RenderCamera } from './camera.js';
import { MaxCullLevels, type OcclusionPyramid } from './compute/cell-cull.js';
import type { MergedRasterInput, MergedRasterParams } from './renderable/merged-culler.js';
import type { KernelRequest, StorageBuffer } from './compute.js';
import type { PipelineRequest } from './context.js';
import type { RenderableValues, Values, RenderableSchema, BaseValues } from './renderable/schema.js';
import type {
  ComputeRenderItem,
  GlobalBindings,
  GraphicsProgram,
  GraphicsRenderItem,
  GraphicsRenderVariant,
  MultiDrawBaseData,
  Transparency,
} from './render-item.js';
import { ValueCell } from '@molstar/core/util/value-cell';
import { idFactory } from '@molstar/core/util/id-factory';
import { Frustum3D } from '@molstar/core/math/geometry/primitives/frustum3d';
import { Plane3D } from '@molstar/core/math/geometry/primitives/plane3d';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { Vec2 } from '@molstar/core/math/linear-algebra/3d/vec2';
import { Vec4 } from '@molstar/core/math/linear-algebra/3d/vec4';
import { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';
import type { GraphicsStats } from './stats.js';
import { getDrawnBoundingSphere, transformSphereAt } from './renderable/util.js';
import { isTimingMode } from '@molstar/core/util/debug';
import type { InstanceGrid } from '@molstar/core/math/geometry/instance-grid';
import { InstanceTransforms } from '@molstar/core/math/geometry/instance-transforms';
import {
  applyPendingGrid,
  getObjectTransforms,
  hasInstanceCells,
  type InstanceGridValues,
  type TransformValues,
} from './transform-parts.js';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { Clip } from '@molstar/core/util/clip';
import { getLodDistances } from './lod-range.js';
import { getLodLevelsBase, type LodFadeBy, LodFadeBys, type LodFadeMode, LodFadeModes } from './lod-pixels.js';
import {
  getCopyBuckets,
  getCopyOrderImage,
  getCopyRange,
  getCopyReach,
  type InstanceExpansion,
  isExpanded,
  writeCopyOrder,
} from './instance-expansion.js';
import type { TextureImage } from './renderable/util.js';
import type { DrawnSegments } from './drawn-levels.js';

// avoiding namespace lookup improved performance in Chrome (Aug 2020)
const p3distanceToPoint = Plane3D.distanceToPoint;
const f3intersectsSphere3D = Frustum3D.intersectsSphere3D;
const s3fromArray = Sphere3D.fromArray;

const getNextRenderableId = idFactory();

// Opaque, unforgeable token identifying "a frame" for cull-cache reuse. Deliberately an
// object identity rather than a plain number: several independent owners (Canvas3D's main
// render loop, ImagePass, PickHelper, RayHelper, ...) each mint their own frame tokens while
// culling the SAME underlying renderables - if `frame` were a plain counter, two unrelated
// owners could coincidentally reach the same integer at the same time and wrongly reuse each
// other's cull result. Object identity (`===`) makes that structurally impossible: a token
// from one owner can never equal a token from another, no coordination between owners needed.
declare const frameBrand: unique symbol;
export type Frame = { readonly [frameBrand]: never };

/**
 * A cap's surface as it cuts instances (`Renderable.renderSegments`): the camera's plane and frustum as an object is
 * culled by (unscaled), the camera's own plane (`plane` may be frozen: `RendererProps.freezeLevels`), the near plane's
 * distance or the clip object (`clipObjects` and its index), and the frame (the
 * lists of one kept for its passes)
 */
export type InstanceCut = {
  readonly plane: Plane3D;
  readonly ownPlane: Plane3D;
  readonly frustum: Frustum3D;
  readonly distance: number;
  readonly clipObjects: Clip.Objects | undefined;
  readonly clipIndex: number;
  readonly frame: Frame;
};

/** the share of an instance's distance its level's range is widened by where a cap picks the level (`cutSegment`) */
const CutLevelMargin = 1e-3;
/**
 * Up to as many instances a cell's are looked at one by one where the cell reaches past the distance range or, of levels
 * of ranges, into more than one level (`SegmentedMdbList.cullSegment`): each of a larger cell's is drawn and dropped
 * by the vertex stage
 */
const CellByInstanceMax = 4096;
/**
 * Up to as many instances a level it reaches a cell's are looked at one by one for their spread (`cullSegment`): a
 * larger cell's levels by their random factors take more draw entries than the cell whole nearly always, rolled back
 */
const SpreadCellPerLevel = 4;
/**
 * Up to as many instances an object of ranges is drawn at every level while its item is older than its values
 * (`keepUntilUpdate`): about as much as all of them close up. Of 100,000 it would be billions of triangles
 */
const EveryLevelInstances = 64;

const cutSphere = Sphere3D();
const cutCenter = Vec3();

/** instances a chunk of rows (`setInstanceSpreads`) */
const SpreadRowsChunk = 256;
const spreadRows = new Float32Array(SpreadRowsChunk * 12);
/**
 * The instances' factors on their distances (`getLevelSpread`, an instance in draw order) by the translations of
 * `transforms` (the vertex stage's `aTransform`'s, not the object's transient one) into `out`, grown where short: of
 * the float32 rows the vertex stage reads (`InstanceTransforms.writeAffineRows`), not a pose's double translation, so
 * an instance near an eighth of an Å hashes as the shaders do
 */
export function setInstanceSpreads(
  out: Float32Array,
  transforms: InstanceTransforms,
  count: number,
  spread = LevelSpread,
) {
  const spreads = out.length < count ? new Float32Array(count) : out;
  for (let first = 0; first < count; first += SpreadRowsChunk) {
    const n = Math.min(SpreadRowsChunk, count - first);
    InstanceTransforms.writeAffineRows(transforms, first, n, spreadRows);
    for (let k = 0; k < n; ++k) {
      const o = k * 12;
      spreads[first + k] = getLevelSpread(spreadRows[o + 3], spreadRows[o + 7], spreadRows[o + 11], spread);
    }
  }
  return spreads;
}

/**
 * The instances' spheres as drawn (x, y, z, radius an instance in draw order: `sphere` their invariant one, by the
 * `transforms` and the object's transient one) into `out`, grown where short
 */
export function setInstanceSpheres(
  out: Float32Array,
  transforms: InstanceTransforms,
  count: number,
  sphere: Sphere3D,
  objectTransform: Mat4 | undefined,
) {
  const spheres = out.length < count * 4 ? new Float32Array(count * 4) : out;
  const o = objectTransform;
  const moved = !!o && !Mat4.isIdentity(o);
  const objectScale = moved ? Mat4.getMaxScaleOnAxis(o) : 1;
  for (let k = 0, i = 0; k < count; ++k, i += 4) {
    InstanceTransforms.getPoint(transforms, k, sphere.center, cutCenter);
    if (moved) Vec3.transformMat4(cutCenter, cutCenter, o);
    spheres[i] = cutCenter[0];
    spheres[i + 1] = cutCenter[1];
    spheres[i + 2] = cutCenter[2];
    spheres[i + 3] = sphere.radius * InstanceTransforms.getMaxScale(transforms, k) * objectScale;
  }
  return spheres;
}
/** Mint a new frame token - call this whenever an owner starts a new logical "frame" */
export function createFrame(): Frame {
  return {} as Frame;
}

/**
 * The GPU culling of several objects recorded together (`Renderable.prepareCull`): their buffer clears, then their
 * dispatches in one compute pass (a pass and its begin and end per object cost more than the dispatches of a small
 * object; a clear is not allowed inside a compute pass). Each object's dispatches keep their order
 */
export interface CullBatch {
  readonly clears: (() => void)[];
  readonly dispatches: (() => void)[];
  /** an object recorded its own passes (a page store's: several objects culled as one, by passes in an order) */
  hasOwnPasses: boolean;
}

export type RenderableState = {
  disposed: boolean;
  visible: boolean;
  pickable: boolean;
  colorOnly: boolean;
  /** Drawn in the pick passes only (a hit area larger than what is drawn); false when not given */
  pickOnly?: boolean;
  opaque: boolean;
  writeDepth: boolean;
  /**
   * Draws a part of what another object of the scene already holds (a finer level of detail of copies near the view):
   * its bounds are no new content, so a camera reset never follows them; false when not given
   */
  partial?: boolean;
  /** Of a representation that is an addition (`Representation.State.addition`): a camera reset never follows it */
  addition?: boolean;
};

/** A state whose writes notify its observers (`RenderableState.observe`), as `ValueCell.observe` does for values */
class ObservableRenderableState implements RenderableState {
  observers: Set<ValueCell.Observer> | undefined = undefined;
  private _disposed: boolean;
  private _visible: boolean;
  private _pickable: boolean;
  private _colorOnly: boolean;
  private _pickOnly: boolean;
  private _opaque: boolean;
  private _writeDepth: boolean;
  /** not observed: what a camera reset reads at a commit */
  partial: boolean;
  addition: boolean;

  constructor(state: RenderableState) {
    this._disposed = state.disposed;
    this._visible = state.visible;
    this._pickable = state.pickable;
    this._colorOnly = state.colorOnly;
    this._pickOnly = state.pickOnly ?? false;
    this._opaque = state.opaque;
    this._writeDepth = state.writeDepth;
    this.partial = state.partial ?? false;
    this.addition = state.addition ?? false;
  }

  private notify() {
    const { observers } = this;
    if (observers) for (const o of observers) o.changed = true;
  }

  get disposed() {
    return this._disposed;
  }
  set disposed(v: boolean) {
    if (v === this._disposed) return;
    this._disposed = v;
    this.notify();
  }
  get visible() {
    return this._visible;
  }
  set visible(v: boolean) {
    if (v === this._visible) return;
    this._visible = v;
    this.notify();
  }
  get pickable() {
    return this._pickable;
  }
  set pickable(v: boolean) {
    if (v === this._pickable) return;
    this._pickable = v;
    this.notify();
  }
  get colorOnly() {
    return this._colorOnly;
  }
  set colorOnly(v: boolean) {
    if (v === this._colorOnly) return;
    this._colorOnly = v;
    this.notify();
  }
  get pickOnly() {
    return this._pickOnly;
  }
  set pickOnly(v: boolean) {
    if (v === this._pickOnly) return;
    this._pickOnly = v;
    this.notify();
  }
  get opaque() {
    return this._opaque;
  }
  set opaque(v: boolean) {
    if (v === this._opaque) return;
    this._opaque = v;
    this.notify();
  }
  get writeDepth() {
    return this._writeDepth;
  }
  set writeDepth(v: boolean) {
    if (v === this._writeDepth) return;
    this._writeDepth = v;
    this.notify();
  }
}

export namespace RenderableState {
  /** A state with the values of `state` whose writes notify observers (`observe`) */
  export function create(state: RenderableState): RenderableState {
    return new ObservableRenderableState(state);
  }

  export function isObservable(state: RenderableState) {
    return state instanceof ObservableRenderableState;
  }

  /**
   * `observer.changed` is set when a field of `state` changes, until `unobserve`; states that are not observable
   * (`isObservable`) throw
   */
  export function observe(state: RenderableState, observer: ValueCell.Observer) {
    if (!(state instanceof ObservableRenderableState)) throw new Error('state not observable');
    (state.observers ??= new Set()).add(observer);
  }

  export function unobserve(state: RenderableState, observer: ValueCell.Observer) {
    if (state instanceof ObservableRenderableState) state.observers?.delete(observer);
  }
}

/** Coarser levels an object is drawn by where a view wants them, with a program of their own (`direct-volume-levels.ts`) */
export interface ViewLevels {
  /**
   * For `camera`'s view, drawn at `scale` of its resolution: makes the levels it wants, no pass open; where not
   * `isDrawing` (preparing) has what makes and draws them compiled. Whether a pass was drawn
   */
  prepare(camera: RenderCamera, groupView: Mat4, scale: number, isDrawing: boolean): boolean;
  /**
   * Selects the program for the view prepared, with the levels or without, of the pass whose pipelines `getRequests`
   * tells for the one selected: the other meanwhile where it is being compiled, which this asks for
   */
  selectProgram(getRequests: () => readonly PipelineRequest[]): void;
}

export interface Renderable<T extends RenderableValues> {
  readonly id: number;
  readonly materialId: number;
  /** For pipeline requests (`resources.preparePipelines`) */
  readonly renderItem: GraphicsRenderItem;
  readonly values: T;
  readonly state: RenderableState;

  /** `clipGhost`: the lists of the ghost pass, of what the clip objects remove (`cullSegment`) */
  cull: (
    cameraPlane: Plane3D,
    frustum: Frustum3D,
    isOccluded: ((s: Sphere3D) => boolean) | null,
    stats: GraphicsStats,
    frame: Frame,
    lod: LodView,
    clipGhost?: boolean,
  ) => void;
  /** `clipGhost`: of the ghost pass's lists, as `cull`'s */
  uncull: (lod: LodView, clipGhost?: boolean) => void;
  /**
   * of an object with members whose finer levels of detail are yet to be made (`MergedWants`): the ones this view wants
   * told their owner, where it is drawn not culled (`cull` tells them itself); `force`: whatever the time since the
   * last (a primed view, `Renderer.primeView`)
   */
  tellWants?: (cameraPlane: Plane3D, frustum: Frustum3D, lod: LodView, force?: boolean) => void;
  /**
   * of an object whose members' owner goes by the view (`MergedWants.view`): told a view before anything is culled for
   * it (`Scene.tellView`), what it changes of the members drawn in that view's frame
   */
  tellView?: (cameraPlane: Plane3D, frustum: Frustum3D, lod: LodView) => void;
  /**
   * of an object whose members' finer levels are made as a view wants them (`MergedWants`): settles once what the views
   * told so far want is made and drawn, or given up, the records of its last cull on the GPU read back and told first:
   * whether there was anything to make (or they could not be told: asked again); none: nothing to wait for
   * (`levels-of-detail.md §5`)
   */
  whenViewMade?: () => Promise<boolean> | undefined;
  /** how many of them were made so far, where that takes long (`MergedWants.madeCount`): whether making goes on */
  getViewMadeCount?: () => number;
  /**
   * What views wanted made let go, once the last cull is told (nothing told till then wanted any more): settles once
   * it is, coarser levels drawn in its place; what a view primed after it wants is made by that view alone
   * (`levels-of-detail.md §5`)
   */
  letGoViewMade?: () => Promise<void> | undefined;
  /**
   * every member's finest level made, in a view or not, and kept until released: `made` once it is
   * (`MergedWants.holdFinest`; `levels-of-detail.md §5`)
   */
  holdFinest?: () => { readonly made: Promise<void> | undefined; readonly release: () => void };
  /**
   * The lists of the visible instances its last `cull` or `uncull` left to draw, the sphere raster's too; none: drawn
   * whole, by no list (`readDrawnLevels`)
   */
  getDrawnLists?: () => readonly MultiDrawBaseData[] | undefined;
  /** a merged object's: the level each of its members draws, its lists' theirs together */
  readonly drawnSegments?: DrawnSegments;
  /** of a direct volume: its coarser levels, as a view wants them */
  readonly viewLevels?: ViewLevels;
  /** the kernels its culling on the GPU dispatches (`prepareCull`), compiled ahead by preparing (`Renderer.collect`) */
  readonly cullKernels?: readonly KernelRequest[];
  /**
   * Culls on the GPU, where the renderable does (merged render objects, see `merged-culler.ts`): called by
   * `Renderer.prepareCull` before the passes of `frame` (no pass open), once for a view of it; its `cull` of the same view
   * (`LodView.version`) then draws the result, whatever the frame, till it is culled for another or what was culled
   * changes; with `batch` its clears and dispatches recorded there, run with those of the other objects
   */
  prepareCull?: (
    cameraPlane: Plane3D,
    frustum: Frustum3D,
    frame: Frame,
    lod: LodView,
    pyramid?: OcclusionPyramid,
    raster?: MergedRasterParams,
    batch?: CullBatch,
    /** the ghost pass's lists too (`Renderer.renderClipGhost`), where the object has a ghost */
    clipGhost?: boolean,
    /**
     * the view culled in two phases (Hi-Z on): a pyramid to come where `pyramid` is none yet (an app's first frames),
     * what a cull without one needs not what the view will (a page store's frame slots sized by it)
     */
    twoPhase?: boolean,
  ) => boolean;
  /**
   * Culls on the GPU for a view drawn by other passes than a frame's first (`Renderer.prepareCullView`; no pass open), not
   * tested against the frame's pyramid: nothing where what was culled last is of that view and stands, or the CPU culls it
   * (`leaveCull`). `isWhole`: all the same, nothing left out as hidden (the thickness). It replaces the last culling: the
   * next `prepareCull` culls the frame's view again. `isPrimed`: whole, nothing drawn of it, what it wants made for an
   * image or a frame after it (`Renderer.primeView`). `raster`: split for the sphere raster, as `prepareCull` (none for
   * an object a frame leaves to the CPU culling). `twoPhase`, `pyramid`: as `prepareCull`'s, the levels those of the
   * farthest backs (`OcclusionPyramid.isBack`)
   */
  prepareCullView?: (
    cameraPlane: Plane3D,
    frustum: Frustum3D,
    lod: LodView,
    isWhole?: boolean,
    isPrimed?: boolean,
    raster?: MergedRasterParams,
    twoPhase?: boolean,
    pyramid?: OcclusionPyramid,
  ) => boolean;
  /**
   * A frame that leaves it to the CPU culling (`rasterSpheres`): what the GPU culled for an earlier one let go. Why: that
   * was hidden by what was drawn then, and nothing culls it again while the frames leave it out
   */
  leaveCull?: () => void;
  /**
   * Culled on the GPU for the sphere raster only (`gpuCulling` 'auto' by its spheres, not its instances): its spheres;
   * `Renderer.prepareCull` leaves it to the CPU culling where the raster does not take it. Undefined for the others
   */
  readonly rasterSpheres?: number;
  /** Whether the second phase of the last GPU culling is to run (`MergedCuller.dispatchSecond`) */
  needsCullSecond?: () => boolean;
  /** That second phase against `pyramid` (no pass open); none: left out; `batch` as `prepareCull`'s */
  prepareCullSecond?: (pyramid: OcclusionPyramid | undefined, batch?: CullBatch) => boolean;
  /**
   * The instances culled on the GPU for this view, for kernels drawing them (the sphere raster): where it draws the GPU
   * culling's lists (`cull` decides alike); undefined where it draws the CPU culling's
   */
  getRasterInput?: (lod: LodView) => MergedRasterInput | undefined;
  /**
   * Whether the sphere raster draws the instances of `getRasterInput` in the pass being drawn (set by the renderer for
   * the passes of the raster's view that resolve it, `sphere-raster-pass.ts`): the impostors leave them out; part of
   * `drawVersion`
   */
  rasterDrawn?: boolean;
  render: (variant: GraphicsRenderVariant, globals: GlobalBindings) => void;
  /**
   * Draws the marked instances alone (the marking mask, `getMarkedLists`) where they are few against all, else as
   * `render`; after the frame's `cull`. `markedDrawVersion` is its `drawVersion`
   */
  renderMarked?: (variant: GraphicsRenderVariant, globals: GlobalBindings) => void;
  /**
   * The view of the marked lists, in place of `cull` (unscaled): true where `renderMarked` draws them, the object then
   * needs no `cull` for it (on WebGL, a cull with occlusion is redone every redraw)
   */
  prepareMarked?: (cameraPlane: Plane3D, frustum: Frustum3D, lod: LodView) => boolean;
  readonly markedDrawVersion?: number;
  /** Draws the instances the second phase found (`prepareCullSecond`), nothing where it did not run */
  renderSecond?: (variant: GraphicsRenderVariant, globals: GlobalBindings) => void;
  /** Cached clip info, `undefined` if there are no clip objects */
  getClipInfo: () => ClipInfo | undefined;
  /**
   * whether a cap's surface may cut a copy of a page store's object: without, every one drawn would be marked and
   * filled where none is cut
   */
  readonly cutsCopies?: (cut: InstanceCut) => boolean;
  /**
   * Draws the instances that the near plane or a clip object may cut, told apart by the GPU's cull: what a
   * solid-interior cap draws in place of all drawn; `second` those the second phase found (`renderSecond`). Undefined
   * while the GPU does not cull the object
   */
  readonly renderCut?: (variant: GraphicsRenderVariant, globals: GlobalBindings, second: boolean) => void;
  /** The bounding spheres of the objects drawn together (merged render objects), unscaled; none where not known */
  getSegmentSpheres?: () => readonly Sphere3D[];
  /**
   * Draws a solid-interior cap's instances: of the listed objects of those drawn together (`getSegmentSpheres`,
   * ascending indices; all where none is listed) those its surface `cut` cuts, each at its level. Undefined while the
   * GPU culls the object: its caps are then of what the cull told apart (`renderCut`)
   */
  readonly renderSegments?: (
    variant: GraphicsRenderVariant,
    globals: GlobalBindings,
    segments: readonly number[],
    cut: InstanceCut,
  ) => void;
  /**
   * A version of what `renderSegments` draws of `segments` with `cut` (the instances cut move with the view while the
   * objects cut stay): a recording of its draws replays while it stays
   */
  getSegmentsVersion?: (segments: readonly number[], cut: InstanceCut) => number;
  /**
   * The cells of the objects drawn together (merged render objects' members) that change without an update of the
   * object (their marks) and that `update` reads: a change of them is a change of the object's values (`DrawTable`
   * observes them with its own)
   */
  readonly memberCells?: readonly ValueCell<unknown>[];
  getByteCount: () => number;
  getProgram: (variant: GraphicsRenderVariant) => GraphicsProgram;
  setTransparency: (transparency: Transparency) => void;
  /** Incremented when the programs change other than through the values (`setTransparency`) */
  readonly programVersion: number;
  /**
   * Advances when what decides the draw calls besides the values and the program changes: the ranges of the instances
   * and levels of detail drawn (`cull`, `uncull`), the level uniforms; equal versions mean the same calls
   * (what a recorded pass replays). Compared by those writing the ranges, a number to read
   */
  /**
   * culled on the GPU: whether its lists draw only the records with instances, a still camera's (undefined where not
   * culled on the GPU this frame)
   */
  readonly recordsCompact?: boolean;
  /** culled on the GPU: advances where the records its lists draw changed, without its `drawVersion` until it culls */
  readonly recordsVersion?: number;
  readonly drawVersion: number;
  /**
   * the renderable's values read again; `observedOnly`: only its observed cells changed (`Scene.updateChanged`), a
   * merged object's members read where their observed cells changed (`memberCells`)
   */
  update: (observedOnly?: boolean) => void;
  dispose: () => void;
}

const levelIds = new WeakMap<MultiDrawBaseData, number>();
let nextLevelId = 1;

/**
 * A key written in place (`Renderable.appendDrawKey`): its first `length` values; `values` keeps its storage when
 * written again from the start (`length` set to 0), which a plain array cleared to be pushed to again does not
 */
export interface DrawKey {
  readonly values: number[];
  length: number;
}

export function DrawKey(): DrawKey {
  return { values: [], length: 0 };
}

export namespace DrawKey {
  export function add(key: DrawKey, v: number) {
    key.values[key.length++] = v;
  }

  export function areEqual(a: DrawKey, b: DrawKey) {
    if (a.length !== b.length) return false;
    const x = a.values;
    const y = b.values;
    for (let i = 0, il = a.length; i < il; ++i) {
      if (x[i] !== y[i]) return false;
    }
    return true;
  }
}

/** A counter `createDrawVersion`s share: their versions then never the same for different keys */
export function createDrawVersionCounter() {
  return { version: 0 };
}

/**
 * A version of what `append` writes (`Renderable.drawVersion`): it advances when a call finds the key changed from
 * the last call's (after writing the ranges); from `counter` where given (shared with other versions)
 */
export function createDrawVersion(
  append: (out: DrawKey) => void,
  counter: { version: number } = createDrawVersionCounter(),
) {
  let last = DrawKey();
  let next = DrawKey();
  let version = counter.version;
  return () => {
    next.length = 0;
    append(next);
    if (!DrawKey.areEqual(next, last)) {
      const t = last;
      last = next;
      next = t;
      counter.version += 1;
      version = counter.version;
    }
    return version;
  };
}

const indirectBufferIds = new WeakMap<StorageBuffer, number>();
let nextIndirectBufferId = 0;
function getIndirectBufferId(buffer: StorageBuffer) {
  let id = indirectBufferIds.get(buffer);
  if (id === undefined) indirectBufferIds.set(buffer, (id = nextIndirectBufferId++));
  return id;
}

/** Appends what decides the draws of `list` (`Renderable.drawVersion`) */
export function appendMdbDrawKey(list: readonly MultiDrawBaseData[], out: DrawKey) {
  DrawKey.add(out, list.length);
  for (const l of list) {
    let id = levelIds.get(l);
    if (id === undefined) levelIds.set(l, (id = nextLevelId++));
    // a replaced level has a draw block of its own
    DrawKey.add(out, id);
    DrawKey.add(out, l.count);
    const { counts, firsts, offsets, instanceCounts, baseVertices, baseInstances, indirect } = l;
    if (indirect) {
      // the arguments are written on the GPU: the draws are the same while the buffer and offset are
      DrawKey.add(out, getIndirectBufferId(indirect.buffer));
      DrawKey.add(out, indirect.byteOffset);
      DrawKey.add(out, indirect.recordsVersion ?? 0);
    }
    for (let i = 0, il = indirect ? 0 : l.count; i < il; ++i) {
      DrawKey.add(out, counts[i]);
      DrawKey.add(out, firsts[i]);
      DrawKey.add(out, offsets[i]);
      DrawKey.add(out, instanceCounts[i]);
      DrawKey.add(out, baseVertices[i]);
      DrawKey.add(out, baseInstances[i]);
    }
    // written into the level's draw block; the cells may be refreshed with equal values, so their values count
    for (const [, cell] of l.uniforms) {
      const v = cell.ref.value as unknown;
      if (typeof v === 'number') DrawKey.add(out, v);
      else if (ArrayBuffer.isView(v) || Array.isArray(v)) {
        const a = v as ArrayLike<number>;
        for (let i = 0; i < a.length; ++i) DrawKey.add(out, a[i]);
      } else DrawKey.add(out, NaN);
    }
  }
}

/**
 * The entries a list starts with: lists grow as culling emits draws (`growMdbData`), so they hold what was drawn, not
 * a draw a cell of every cell (a merged object's members' cells: tens of millions of a large scene's instances); a
 * list culled on the GPU emits none
 */
const InitialMdbCapacity = 1024;

function getMdbData(capacity: number, mdbData?: MultiDrawBaseData): MultiDrawBaseData {
  const length = Math.min(capacity, InitialMdbCapacity);
  if (mdbData && mdbData.instanceCounts.length >= length) {
    return mdbData;
  } else {
    return {
      firsts: new Int32Array(length),
      counts: new Int32Array(length),
      offsets: new Int32Array(length),
      instanceCounts: new Int32Array(length),
      baseVertices: new Int32Array(length),
      baseInstances: new Uint32Array(length),
      count: 0,
      uniforms: [],
    };
  }
}

/** `l`'s arrays grown to hold at least `min` entries (by half again: amortized), its entries kept */
function growMdbData(l: MultiDrawBaseData, min: number) {
  const length = Math.max(min, Math.ceil(l.firsts.length * 1.5), 64);
  const grow = <A extends Int32Array | Uint32Array>(a: A, out: A) => {
    out.set(a.subarray(0, l.count));
    return out;
  };
  l.firsts = grow(l.firsts, new Int32Array(length));
  l.counts = grow(l.counts, new Int32Array(length));
  l.offsets = grow(l.offsets, new Int32Array(length));
  l.instanceCounts = grow(l.instanceCounts, new Int32Array(length));
  l.baseVertices = grow(l.baseVertices, new Int32Array(length));
  l.baseInstances = grow(l.baseInstances, new Uint32Array(length));
}

//

/**
 * Levels of detail: per level its range, the vertices it draws and its spheres' scale. The range
 * in Å of distance from the camera plane, or with `pixelSize` above 0 (the smallest sphere drawn, in CSS pixels) in Å a
 * CSS pixel covers (the last level's maximum `Infinity`),
 * converted to distances per view (`LodView`)
 */
/** The count of a level that is all of a geometry's draw, whatever it is (`LodWholeCount`): read as it is drawn */
export const LodWholeCount = 0x7fffffff;

export type LodLevelsValue = [
  minDistance: number,
  maxDistance: number,
  count: number,
  scale: number,
  /** the level's stride: it draws every stride-th item (`getLodItem`) */
  stride: number,
  /** the level's first index or vertex (0 without): its draw's, `count` from there */
  first?: number,
  /** the level it is of where not its index here (a surface that is one level of several): the debug tint's */
  level?: number,
  /** the Å a mesh's level is moved along its normals in the vertex stage, outwards above 0 (`uLodOffset`) */
  offset?: number,
][] & {
  readonly pixelSize?: number;
  /** the pixels across cylinders are drawn at least at (`uLodOffset`): the object's, not a member's */
  readonly minPixels?: number;
  /**
   * each level a range of the indices of its own (a mesh's levels: `first` and `count`), not every stride-th item of
   * the same ones: drawn by its range without a grid too; an instance at one level, chosen in the vertex stage
   */
  readonly ranges?: boolean;
  /** with `ranges`: the share of a boundary's distance before it over which an instance fades to the next level */
  readonly fade?: number;
  /**
   * with `ranges`, where another object's levels take over from or hand over to these (a page store's member's stages
   * of two objects): the share of the boundary's distance before it over which both draw (the larger of the two
   * objects'); `fade` where none
   */
  readonly overlap?: number;
  /** how these levels' draws use a band's share (`LodFadeMode`): a dither (the default), none, or their size */
  readonly fadeMode?: LodFadeMode;
  /** where a band's share is taken (`LodFadeBy`): by a copy (the default), by its parts' or its fragments' distance */
  readonly fadeBy?: LodFadeBy;
  /**
   * with `ranges`, of a surface in the vertex arena whose levels are surfaces of their own (a page store's member): per
   * level its surface's page table's base in the arena's table buffer (`segmentIsoTableBase`: by the list's level),
   * each below 2^24 (a float's exact integers); `first` then its triangles' first index from the member's own
   */
  readonly isoBases?: readonly number[];
  /**
   * with `isoBases`, of copies culled on the GPU: the triangles of the largest surface of these levels drawn together
   * with others of its size (`IsoClasses`), 0 for none, `auto` by the object's members (`getIsoClassTriangles`),
   * `DefaultIsoClassTriangles` where not given
   */
  readonly classTriangles?: number | 'auto';
  /**
   * with `ranges`, each member's starts its own (a target's far level from its size on screen): merged, the object's
   * ranges all members' together (`Merged.cullLevels`) and a member's own starts its segment's (`writeSegmentLod`)
   */
  readonly own?: boolean;
};

/** The list levels of a clip ghost's draws (`segmentLevelValue`), past the levels: by each member's own (`getGhostLevels`) */
export const GhostNearLevel = 8;
export const GhostFarLevel = 9;

/** Whether the last of `levels` is a target's far level, an octahedron (`LodLevelsValue.own`) */
export function hasFarLevel(levels: LodLevelsValue | undefined) {
  return !!levels?.ranges && !!levels.own && levels.length > 1;
}

/**
 * The levels of a member's clip ghost culled on the GPU (`Renderer.renderClipGhost`): `far` of its copies at its far
 * level, that; `near` of the others, the coarsest before it that is drawn anywhere, whose draw is a coarser one's while
 * its own is not made (a surface made on demand), and nothing where another object draws it. Without a far level the
 * coarsest for both
 */
export function getGhostLevels(levels: LodLevelsValue | undefined) {
  const far = Math.max(0, (levels?.length ?? 0) - 1);
  let near = far;
  if (hasFarLevel(levels)) {
    for (let j = far - 1; j >= 0 && near === far; --j) if (levels![j][0] < levels![j][1]) near = j;
  }
  return { near, far };
}

/**
 * Whether `levels` take a band's share by each part's distance (`LodFadeBy` group, fragment): ranges of indices with a
 * band. Their programs carry it (`dLevelBand`): each fragment its side by its own distance, an instance kept by the
 * levels its extent reaches; by the instance (the default) they pay nothing
 */
export function hasLevelBandByPart(levels: LodLevelsValue | undefined) {
  return !!levels?.ranges && (levels.fade ?? 0) > 0 && (levels.fadeBy ?? 'instance') !== 'instance';
}

/**
 * The share of a level's distance an instance's own distance is spread over (`levelSpreadAt`), by default
 * (`RendererProps.levelSpread`; a view's, `LodView.spread`): an instance is at the level of its distance times
 * `1 + spread (h - 1/2)`, `h` a hash of its placement in [0, 1), the same every frame
 * and in every object that draws it. Why: the instances at one distance change level over a range of the camera's
 * distances, not all at once along one line of the view (a seam sweeping over a layer of many as the camera crosses a
 * boundary)
 */
export const LevelSpread = 0.5;
/** the least of an instance's factor on its distance by `spread`: a level holds instances to its end over it */
export const getLevelSpreadLeast = (spread: number) => 1 - spread / 2;
/** the most of an instance's factor on its distance by `spread` */
export const getLevelSpreadMost = (spread: number) => 1 + spread / 2;

/**
 * The factor on the distance of an instance placed at (x, y, z) by `spread` (`LevelSpread`), as the shaders'
 * `levelSpreadAt` (`lod.wgsl.ts`): its translation in eighths of an Å hashed
 */
export function getLevelSpread(x: number, y: number, z: number, spread = LevelSpread) {
  const qx = (Math.floor(x * 8) + 1048576) >>> 0;
  const qy = (Math.floor(y * 8) + 1048576) >>> 0;
  const qz = (Math.floor(z * 8) + 1048576) >>> 0;
  const key = (Math.imul(qx, 73856093) ^ Math.imul(qy, 19349663) ^ Math.imul(qz, 83492791)) >>> 0;
  if (key === 0) return 1;
  let h = (Math.imul(key, 747796405) + 2891336453) >>> 0;
  h = Math.imul(((h >>> ((h >>> 28) + 4)) ^ h) >>> 0, 277803737) >>> 0;
  h = ((h >>> 22) ^ h) >>> 0;
  return 1 + spread * ((h >>> 8) * (1 / 16777216) - 0.5);
}

/** The largest distance of a level converted from pixel sizes (`LodView`), for an open end */
const MaxLodDistance = 1e9;

/**
 * What converts levels by size on screen (`LodLevelsValue.pixelSize`) into distances: the Å a CSS pixel covers per Å of
 * view depth (perspective), or everywhere (orthographic), from the projection and the viewport's height in CSS pixels
 */
export interface LodView {
  /** Å per CSS pixel per Å of view depth, 0 for orthographic */
  depthScale: number;
  /** Å per CSS pixel everywhere, for orthographic (0 for perspective) */
  pixelSize: number;
  /**
   * The number of the renderer's culling view (the frustum, the camera plane and these scales): the same for the same
   * (`createViewNumbers`). What was culled for a view is kept by it; 0 for none known (never the same)
   */
  version: number;
  /**
   * an image's render (`Renderer.setStillViews`): it tells nothing of what its view wants, primed before it
   * (`Renderer.primeView`): a tile's part of the view would have what the others want let go
   */
  still: boolean;
  /**
   * the share the vertex stage spreads an instance's distance for its level over (`RendererProps.levelSpread`,
   * `levelSpreadAt`), 0 none (always without integers in shaders): the culls' the same
   */
  spread: number;
  /**
   * the Å a CSS pixel covers per Å from the camera plane, of the canvas (an image's too), orthographic views as the
   * perspective one of their camera: what objects' own ranges by size on screen are read by (`LodUnit`); 0 or none:
   * not known, such a range every distance
   */
  layerScale?: number;
}

export function LodView(): LodView {
  // spread as the renderer sets it (its context's integers in shaders): none where unknown
  return { depthScale: 0, pixelSize: 0, version: 0, still: false, spread: 0, layerScale: 0 };
}

export namespace LodView {
  /** the version of the ghost pass's view (`Renderer.renderClipGhost`, its levels coarser) of the view of `version` */
  export function getGhostVersion(version: number) {
    return version > 0 ? version + 1 : 0;
  }

  /** `2 / P[1][1]` is `2 tan(fov / 2)` (perspective) or the view's height (orthographic), `height` in CSS pixels */
  export function set(out: LodView, projection: Mat4, height: number, orthographic: boolean) {
    const s = height > 0 ? 2 / (projection[5] * height) : 0;
    out.depthScale = orthographic ? 0 : s;
    out.pixelSize = orthographic ? s : 0;
    return out;
  }

  /**
   * The Å a CSS pixel covers per Å from the camera plane (`layerScale`), `height` in CSS pixels; an orthographic view's
   * by the distance to its target (`targetDistance`, else 0), where its size on screen is the perspective one's
   */
  export function getLayerScale(projection: Mat4, height: number, targetDistance: number) {
    const s = height > 0 ? 2 / (projection[5] * height) : 0;
    // by the projection, not the camera's mode: an XR eye's is a perspective one whatever the canvas's
    return targetDistance > 0 && projection[15] !== 0 ? s / targetDistance : s;
  }

  /**
   * Level `j`'s range in distances, into `out` (min, max): as they are without `pixelSize`; with it the
   * pixel sizes divided by the depth scale, or (orthographic, or no view yet) all distances for the level of the view's
   * pixel size and none for the others; none for a level that ends where it starts (no band of it before either: the
   * level after it fades with the one before)
   */
  export function getRange(levels: LodLevelsValue, j: number, view: LodView, out: number[]) {
    const [min, max] = levels[j];
    if (!((levels.pixelSize ?? 0) > 0)) {
      out[0] = min;
      out[1] = max;
    } else if (view.depthScale > 0 && min < max) {
      const k = view.depthScale;
      // a level's instances fade in over a band before its range (`LodLevelsValue.fade`): culled and drawn from there
      out[0] = (min / k) * (1 - (levels.fade ?? 0));
      out[1] = Math.min(max / k, MaxLodDistance);
    } else {
      const drawn = min <= view.pixelSize && view.pixelSize < max;
      out[0] = drawn ? 0 : -2;
      out[1] = drawn ? MaxLodDistance : -1;
    }
    return out;
  }
}

/** The minimal set of values needed to cull a (segment of a) render item. */
export type CullValues = {
  readonly drawCount: ValueCell<number>;
  readonly instanceCount: ValueCell<number>;
  readonly uLod: ValueCell<Vec4>;
  readonly instanceGrid: ValueCell<InstanceGrid>;
  /** culled and decimated by cells (`hasInstanceCells`) */
  readonly instanceCellSize: ValueCell<number>;
  readonly boundingSphere: ValueCell<Sphere3D>;
  readonly lodLevels?: ValueCell<unknown>;
  /** clip objects without a clipping layer cull what they clip whole (`getCullClipObjects`) */
  readonly dClipObjects?: ValueCell<boolean>;
  readonly dClipping?: ValueCell<boolean>;
  readonly clipObjects?: ValueCell<Clip.Objects>;
  /** instance clipping tests an instance's center: the grid's spheres shrunk to the centers (`getCullClipShrink`) */
  readonly dClipVariant?: ValueCell<string>;
  readonly invariantBoundingSphere?: ValueCell<Sphere3D>;
  /** the transient transform of an object shown moved (`TransformData.uObjectTransform`): the grid moved by it */
  readonly uObjectTransform?: ValueCell<Mat4>;
  /** the placement `uObjectTransform` applies too, the bounds placed by it already (`DrawnBoundsValues`) */
  readonly objectPlacement?: ValueCell<Mat4>;
};

/** The moved copies of instance grids (`getCullGrid`), by the grid's cell */
const movedGrids = new WeakMap<
  ValueCell<InstanceGrid>,
  { grid: number; transform: number; value: InstanceGrid; cells: Float32Array; batches: Float32Array }
>();
const movedSphere = Sphere3D();

/**
 * The instance grid culling tests: the object's, or with a transient transform (`uObjectTransform`) a copy with its cell
 * and batch spheres moved by it (as many as the cells, not the instances; a new object per transform, so what is cached
 * by the grid, the clip classes, is classified again)
 */
export function getCullGrid(values: CullValues): InstanceGrid {
  const grid = values.instanceGrid.ref.value;
  const cell = values.uObjectTransform;
  if (!cell || Mat4.isIdentity(cell.ref.value)) return grid;
  let e = movedGrids.get(values.instanceGrid);
  if (e && e.grid === values.instanceGrid.ref.version && e.transform === cell.ref.version) return e.value;
  const transform = cell.ref.value;
  const scale = Mat4.getMaxScaleOnAxis(transform);
  const cells = e && e.cells.length === grid.cellSpheres.length ? e.cells : new Float32Array(grid.cellSpheres.length);
  const batches =
    e && e.batches.length === grid.batchSpheres.length ? e.batches : new Float32Array(grid.batchSpheres.length);
  for (let i = 0, il = grid.cellSpheres.length / 4; i < il; ++i) {
    Sphere3D.toArray(transformSphereAt(movedSphere, grid.cellSpheres, i, transform, scale), cells, i * 4);
  }
  for (let i = 0, il = grid.batchSpheres.length / 4; i < il; ++i) {
    Sphere3D.toArray(transformSphereAt(movedSphere, grid.batchSpheres, i, transform, scale), batches, i * 4);
  }
  e = {
    grid: values.instanceGrid.ref.version,
    transform: cell.ref.version,
    value: { ...grid, cellSpheres: cells, batchSpheres: batches },
    cells,
    batches,
  };
  movedGrids.set(values.instanceGrid, e);
  return e.value;
}

/** The bounds culling tests an object without a grid by: as drawn (`getDrawnBoundingSphere`) */
function getCullBoundingSphere(values: CullValues): Sphere3D {
  return getDrawnBoundingSphere(values);
}

/**
 * The clip objects `values` cull by: those of an object without a clipping layer (its flags exempt groups), undefined
 * otherwise; a sphere they clip whole (`Clip.classifySphere`) is not drawn, whatever the variant (pixel: every point of
 * it clipped; instance: every center in it)
 */
export function getCullClipObjects(values: CullValues): Clip.Objects | undefined {
  if (!values.dClipObjects?.ref.value || values.dClipping?.ref.value) return undefined;
  const objects = values.clipObjects?.ref.value;
  return objects && objects.count > 0 ? objects : undefined;
}

/**
 * By how much the grid's spheres shrink before they are classified: instance clipping (the vertex stage's
 * `clip_instance`) tests an instance's center, and the centers of a cell lie within its sphere less the invariant
 * radius (the box of the centers expanded by it, `calcInstanceGrid`; a batch's the same by its cells' largest radius);
 * a little less, for the rounding of the float spheres
 */
function getCullClipShrink(values: CullValues) {
  if (values.dClipVariant?.ref.value !== 'instance') return 0;
  return (values.invariantBoundingSphere?.ref.value.radius ?? 0) * 0.999;
}

/**
 * The classes (`Clip.SphereClass`) of an instance grid's batches and cells against clip objects: view-independent, so
 * classified once per grid and clip version, not per cull (the CPU culling runs per frame with an occlusion test)
 */
type GridClipClasses = {
  objects: Clip.Objects;
  version: number;
  shrink: number;
  batches: Uint8Array;
  cells: Uint8Array;
};
const gridClipClasses = new WeakMap<InstanceGrid, GridClipClasses>();
const clipClassSphere = Sphere3D();
function getGridClipClasses(
  grid: InstanceGrid,
  objects: Clip.Objects,
  version: number,
  shrink: number,
): GridClipClasses {
  let c = gridClipClasses.get(grid);
  if (c && c.objects === objects && c.version === version && c.shrink === shrink) return c;
  const { batchCount, batchSpheres, cellCount, cellSpheres } = grid;
  c = { objects, version, shrink, batches: new Uint8Array(batchCount), cells: new Uint8Array(cellCount) };
  const s = clipClassSphere;
  for (let k = 0; k < batchCount; ++k) {
    Sphere3D.fromArray(s, batchSpheres, k * 4);
    s.radius = Math.max(0, s.radius - shrink);
    c.batches[k] = Clip.classifySphere(objects, s);
  }
  for (let i = 0; i < cellCount; ++i) {
    Sphere3D.fromArray(s, cellSpheres, i * 4);
    s.radius = Math.max(0, s.radius - shrink);
    c.cells[i] = Clip.classifySphere(objects, s);
  }
  gridClipClasses.set(grid, c);
  return c;
}

export type CullSegment = {
  /** first vertex of the segment, for non-indexed draws */
  first: number;
  /** byte offset into the element buffer, for indexed draws */
  offset: number;
  /** first instance of the segment in the instanced attributes */
  instanceBase: number;
};

export const ZeroCullSegment: CullSegment = { first: 0, offset: 0, instanceBase: 0 };

/**
 * A multi-draw-base-data list (one entry per lod level) that can be filled
 * from multiple segments sharing one render item.
 */
export interface SegmentedMdbList {
  readonly list: MultiDrawBaseData[];
  /**
   * resize and reset the list and refresh the per-level uLod (and, if segmented, uLodLevel) uniforms; `expanded` gives
   * each level its first pose (`uCopyBase`, `expandedSegment`)
   */
  prepare: (
    lodCell: ValueCell<unknown> | undefined,
    capacity: number,
    segmented: boolean,
    lod: LodView,
    expanded?: boolean,
  ) => LodLevelsValue | undefined;
  /** append a draw entry, extending the previous entry when contiguous */
  append: (
    l: MultiDrawBaseData,
    first: number,
    offset: number,
    count: number,
    instanceCount: number,
    baseInstance: number,
  ) => void;
  /**
   * Cull a segment against its instance grid and append draw entries, the levels' ranges those of the last `prepare`
   * (`lodLevels` gives the segment's vertex counts per level).
   * Returns false without appending if the segment has no usable grid.
   * With `wholeSegmentFallback` gridless segments are instead culled as a
   * whole using their bounding sphere. `spheres` the instances' as drawn (`setInstanceSpheres`), `spreads` their
   * factors on their distances (`setInstanceSpreads`): with both, a cell's instances across a level's boundary of
   * levels by stride each at its own level where that takes no more draw entries than the cell whole, else and
   * without the cells at every level their spread reaches
   */
  cullSegment: (
    values: CullValues,
    segment: CullSegment,
    lodLevels: LodLevelsValue | undefined,
    cameraPlane: Plane3D,
    frustum: Frustum3D,
    isOccluded: ((s: Sphere3D) => boolean) | null,
    stats: GraphicsStats,
    wholeSegmentFallback: boolean,
    clipGhost?: boolean,
    spheres?: () => Float32Array,
    spreads?: () => Float32Array,
  ) => boolean;
  /** append draw entries for the whole segment without culling */
  fullSegment: (values: CullValues, segment: CullSegment, lodLevels: LodLevelsValue | undefined) => void;
  /**
   * An expanded object's draws (`instance-expansion.ts`, the lists of a `prepare` with `expanded`): its poses culled by
   * their spheres (moved by the object transform) as a gridless object, a draw a level of its instances times the
   * poses whose sphere reaches the level's distances (the vertex stage drops an instance outside them); `order` the
   * poses seen, a level's after the one before (its `uCopyBase`), returned with their count; all of them without a
   * view (`frustum` undefined: uncull); a copy drawn by the object of its template's coarse level by the view
   * (`getCopyLevels`; without a view the template whole)
   */
  expandedSegment: (
    values: CullValues,
    lodLevels: LodLevelsValue | undefined,
    expansion: InstanceExpansion,
    lod: LodView,
    cameraPlane: Plane3D | undefined,
    frustum: Frustum3D | undefined,
    isOccluded: ((s: Sphere3D) => boolean) | null,
    stats: GraphicsStats | undefined,
    clipGhost: boolean,
    order: Uint32Array,
  ) => ExpandedPoses;
  /**
   * append draw entries for the instances with a count above 0 (`counts` by instance id, `MarkerData.markerInstanceCounts`)
   * in the frustum, each at the levels its sphere reaches (`positions` the draw position of each id, as the grid
   * reordered them: `createInstancePositions`; `transforms` in draw order, either encoding, `sphere` their invariant one), as
   * `cullSegment` a cell; no occlusion: the hidden ones are drawn too (their ghost edges)
   */
  markedSegment: (
    values: CullValues,
    segment: CullSegment,
    lodLevels: LodLevelsValue | undefined,
    counts: Uint32Array,
    positions: Uint32Array,
    transforms: InstanceTransforms,
    sphere: Sphere3D,
    cameraPlane: Plane3D,
    frustum: Frustum3D,
  ) => void;
  /**
   * Appends a draw an instance a cap's surface cuts (`cut`: the near plane, or a clip object), with `inView` those the
   * frustum holds alone, at its
   * levels as `markedSegment`; `spheres` the instances' as drawn (`setInstanceSpheres`), `spreads` their factors on
   * their distances in the same order (`setInstanceSpreads`)
   */
  cutSegment: (
    values: CullValues,
    segment: CullSegment,
    lodLevels: LodLevelsValue | undefined,
    spheres: Float32Array,
    cut: InstanceCut,
    inView: boolean,
    own?: MemberGrid,
    spreads?: () => Float32Array,
  ) => void;
}

/**
 * A merged object's member's grid of its instances, the cells' and batches' ranges of slots: its own where its grid is
 * pending (culled on the GPU; `order` its slots' instances, `cellInstance`), else its built one (the slots the instances)
 */
export type MemberGrid = { readonly grid: InstanceGrid; readonly order?: Uint32Array };

/**
 * The poses an expanded object's draws read (`SegmentedMdbList.expandedSegment`): its own, `order`'s `count` of them;
 * or its template's (`shared`, `getCopyOrderImage`: a level's draws from their slice, `sharedCount` of the order
 * read), its own then not written
 */
export type ExpandedPoses = {
  order: Uint32Array;
  count: number;
  shared: TextureImage<Float32Array> | undefined;
  sharedCount: number;
};

/**
 * The frustum's planes and the camera plane as coefficients (`[nx, ny, nz, constant]` each, the camera plane last), set
 * per cull: the sphere tests run per batch and cell of the instance grids, reading the spheres straight from their arrays
 * (through `Frustum3D`, `Plane3D` and `Sphere3D` they cost about 90% of a rotating frame of 100k instances)
 */
const cullPlanes = new Float64Array(28);

function setCullPlanes(frustum: Frustum3D, cameraPlane: Plane3D) {
  for (let i = 0; i < 6; ++i) {
    const { normal, constant } = frustum[i as 0];
    cullPlanes[i * 4] = normal[0];
    cullPlanes[i * 4 + 1] = normal[1];
    cullPlanes[i * 4 + 2] = normal[2];
    cullPlanes[i * 4 + 3] = constant;
  }
  cullPlanes[24] = cameraPlane.normal[0];
  cullPlanes[25] = cameraPlane.normal[1];
  cullPlanes[26] = cameraPlane.normal[2];
  cullPlanes[27] = cameraPlane.constant;
}

/** As `Frustum3D.intersectsSphere3D` with the planes of `setCullPlanes` */
function intersectsCullFrustum(x: number, y: number, z: number, r: number) {
  const p = cullPlanes;
  for (let i = 0; i < 24; i += 4) {
    if (p[i] * x + p[i + 1] * y + p[i + 2] * z + p[i + 3] < -r) return false;
  }
  return true;
}

/** As `Frustum3D.containsSphere3D` with the planes of `setCullPlanes` */
function containedInCullFrustum(x: number, y: number, z: number, r: number) {
  const p = cullPlanes;
  for (let i = 0; i < 24; i += 4) {
    if (p[i] * x + p[i + 1] * y + p[i + 2] * z + p[i + 3] < r) return false;
  }
  return true;
}

/** As `Plane3D.distanceToPoint` of the camera plane of `setCullPlanes` */
function cullCameraDistance(x: number, y: number, z: number) {
  const p = cullPlanes;
  return p[24] * x + p[25] * y + p[26] * z + p[27];
}

export function createSegmentedMdbList(): SegmentedMdbList {
  const list: MultiDrawBaseData[] = [];
  let lodLevelsVersion = -1;
  /** the cell `lodLevelsVersion` is of: a merged object's prepare takes its cull's levels or a member's */
  let lodLevelsCell: ValueCell<unknown> | undefined;
  // the view the level uniforms were converted with (levels by pixel size)
  let lodDepthScale = -1;
  let lodPixelSize = -1;
  const range: number[] = [0, 0, 0];

  const s = Sphere3D();
  const markedCenter = Vec3();

  // flattened lod tuples, avoids nested array loads in the hot cell loop; the ranges in distances (`prepare`) widened
  // by the instances' spread (`LevelSpread`): what a level may draw, the vertex stage drawing a sphere or an instance
  // at the level of its own distance times its instance's factor; `levelMin`,
  // `levelMax` the ranges themselves (an instance's level by its factor, `spreads`)
  const lodMin: number[] = [];
  const lodMax: number[] = [];
  const levelMin: number[] = [];
  const levelMax: number[] = [];
  /** whether the levels of the last `prepare` are spread (the view's `spread`) */
  let levelsSpread = false;
  /** the view's scale the objects' own ranges are read by (`LodView.layerScale`), of the last `prepare` */
  let layerScale = 0;
  const ownRange: [number, number] = [0, 0];
  /** the lists' counts and their last entries' instances before a cell's one by one by the spread (`cullSegment`) */
  const spreadCounts: number[] = [];
  const spreadLasts: number[] = [];
  const lodCount: number[] = [];
  /** a level's first index or vertex (`LodLevelsValue`'s `first`), after the segment's */
  const lodFirst: number[] = [];
  function setLevelDraws(lodLevels: LodLevelsValue | undefined, drawCount: number) {
    const levelCount = lodLevels ? lodLevels.length : 0;
    for (let j = 0; j < levelCount; ++j) {
      lodFirst[j] = lodLevels![j][5] ?? 0;
      // a level that is all of the draw (`LodWholeCount`): the draw's count as it is now; else its own (a merged
      // member's as its buffers hold them, which its draw count may be ahead of)
      const count = lodLevels![j][2];
      lodCount[j] = count === LodWholeCount ? Math.max(0, drawCount - lodFirst[j]) : count;
    }
    // the levels it lacks of those the lists are of (a merged object's, its first member's: a member of fewer while
    // its own changed and the members are not grouped again yet): all of its draw, not the segment before's ranges
    for (let j = levelCount; j < lodMin.length; ++j) {
      lodFirst[j] = 0;
      lodCount[j] = drawCount;
    }
    return levelCount;
  }
  /** `emit` of level `j`'s range of a segment: its first vertex, or index (element offsets are in bytes, of 4) */
  function emitLevel(j: number, first: number, offset: number, count: number, instances: number, base: number) {
    // a level the segment has nothing of (a member's count: its geometry not drawn at it)
    if (count === 0) return;
    const f = lodFirst[j];
    emit(list[j], first + f, offset + f * 4, count, instances, base);
  }

  function prepare(
    lodCell: ValueCell<unknown> | undefined,
    capacity: number,
    segmented: boolean,
    lod: LodView,
    expanded = false,
  ): LodLevelsValue | undefined {
    layerScale = lod.layerScale ?? 0;
    const lodLevels = lodCell?.ref.value as LodLevelsValue | undefined;
    const hasLodLevels = !!lodLevels && lodLevels.length > 0;
    const levelCount = hasLodLevels ? lodLevels.length : 1;
    // segmented (merged) items also carry their segments' level scales and strides (`tSegment`, up to 4 levels, the
    // level by `uLodLevel`) - members' can differ, unlike min/max; unmerged ones the level's stride (`uLodStride`: quad
    // `p` draws item `p * stride`), and a mesh's level its offset along its normals (`uLodOffset`, merged a segment's
    // by `uLodLevel`), how its band is taken (`uLodFade`), and merged the view its members' own starts are taken by
    // (`uLodView`); an expanded object's its first pose after them
    const lodUniforms = hasLodLevels ? (segmented ? 6 : 5) : 0;
    const uniformCount = lodUniforms + (expanded ? 1 : 0);

    list.length = levelCount;
    const viewChanged =
      (lodLevels?.pixelSize ?? 0) > 0 && (lod.depthScale !== lodDepthScale || lod.pixelSize !== lodPixelSize);
    const uniformsNeedUpdate =
      hasLodLevels && (lodCell !== lodLevelsCell || lodCell!.ref.version !== lodLevelsVersion || viewChanged);
    const levelUniform = segmented ? 'uLodLevel' : 'uLodStride';
    levelsSpread = hasLodLevels && lod.spread > 0;
    for (let j = 0; j < levelCount; ++j) {
      let l = getMdbData(capacity, list[j]);
      // a level's uniforms are those of its draw block (WebGPU's, made at the level's first draw, by the level): a
      // level of other uniforms (lod levels on or off) is another object, not the same one's emptied or filled
      const layoutChanged =
        l.uniforms.length !== uniformCount ||
        (hasLodLevels && l.uniforms[1][0] !== levelUniform) ||
        (expanded && l.uniforms[lodUniforms][0] !== 'uCopyBase');
      if (l === list[j] && layoutChanged) l = getMdbData(capacity);
      list[j] = l;
      l.count = 0;
      if (expanded && l.uniforms.length !== uniformCount) {
        l.uniforms.length = uniformCount;
        l.uniforms[lodUniforms] = ['uCopyBase', ValueCell.create(0)];
      }
      if (hasLodLevels) {
        LodView.getRange(lodLevels, j, lod, range);
        levelMin[j] = range[0];
        levelMax[j] = range[1];
        lodMin[j] = levelsSpread ? range[0] / getLevelSpreadMost(lod.spread) : range[0];
        lodMax[j] = levelsSpread ? range[1] / getLevelSpreadLeast(lod.spread) : range[1];
        let created = false;
        if (l.uniforms[0]?.[0] !== 'uLod') {
          l.uniforms.length = uniformCount;
          l.uniforms[0] = ['uLod', ValueCell.create(Vec4())];
          l.uniforms[1] = segmented
            ? ['uLodLevel', ValueCell.create(Math.min(j, MaxCullLevels - 1))]
            : ['uLodStride', ValueCell.create(lodLevels[j][4] ?? 1)];
          l.uniforms[2] = ['uLodIndex', ValueCell.create(lodLevels[j][6] ?? j)];
          l.uniforms[3] = ['uLodOffset', ValueCell.create(lodLevels[j][7] ?? 0)];
          l.uniforms[4] = ['uLodFade', ValueCell.create(Vec2())];
          if (segmented) l.uniforms[5] = ['uLodView', ValueCell.create(Vec2())];
          created = true;
        }
        if (uniformsNeedUpdate || created) {
          ValueCell.update(
            l.uniforms[0][1],
            Vec4.set(
              l.uniforms[0][1].ref.value as Vec4,
              levelMin[j],
              levelMax[j],
              // the band a level's instances fade over (a mesh's levels, by distance: `cull_level_instance_wgsl`)
              lod.depthScale > 0 ? (lodLevels.fade ?? 0) : 0,
              lodLevels[j][3],
            ),
          );
          if (!segmented) ValueCell.updateIfChanged(l.uniforms[1][1], lodLevels[j][4] ?? 1);
          ValueCell.updateIfChanged(l.uniforms[2][1], lodLevels[j][6] ?? j);
          // of cylinders the least radius: by the distance, or below 0 of any (orthographic, `min_pixels`)
          const { minPixels } = lodLevels;
          const offset = !minPixels
            ? (lodLevels[j][7] ?? 0)
            : lod.depthScale > 0
              ? (minPixels / 2) * lod.depthScale
              : (-minPixels / 2) * lod.pixelSize;
          ValueCell.updateIfChanged(l.uniforms[3][1], offset);
          // a merged member's own level starts into distances (`uLodView`, as `LodView.getRange` the object's)
          if (segmented) {
            const pixelLevels = (lodLevels.pixelSize ?? 0) > 0;
            const view = l.uniforms[5][1] as ValueCell<Vec2>;
            Vec2.set(
              view.ref.value,
              !pixelLevels ? 1 : lod.depthScale > 0 ? 1 / lod.depthScale : 0,
              pixelLevels && !(lod.depthScale > 0) ? lod.pixelSize : 0,
            );
            ValueCell.update(view, view.ref.value);
          }
          // the levels' fade mode and where a band's share is taken (`levelRangeFade`, `level_band_fragment_wgsl`)
          const fade = l.uniforms[4][1] as ValueCell<Vec2>;
          Vec2.set(
            fade.ref.value,
            Math.max(0, LodFadeModes.indexOf(lodLevels.fadeMode ?? 'dither')),
            Math.max(0, LodFadeBys.indexOf(lodLevels.fadeBy ?? 'instance')),
          );
          ValueCell.update(fade, fade.ref.value);
        }
      }
    }

    if (uniformsNeedUpdate) {
      lodLevelsVersion = lodCell!.ref.version;
      lodLevelsCell = lodCell;
      lodDepthScale = lod.depthScale;
      lodPixelSize = lod.pixelSize;
    }

    return hasLodLevels ? lodLevels : undefined;
  }

  function emit(
    l: MultiDrawBaseData,
    first: number,
    offset: number,
    count: number,
    instanceCount: number,
    baseInstance: number,
  ) {
    const o = l.count;
    if (
      o > 0 &&
      l.firsts[o - 1] === first &&
      l.offsets[o - 1] === offset &&
      l.counts[o - 1] === count &&
      l.baseInstances[o - 1] + l.instanceCounts[o - 1] === baseInstance
    ) {
      l.instanceCounts[o - 1] += instanceCount;
    } else {
      if (o >= l.firsts.length) growMdbData(l, o + 1);
      l.firsts[o] = first;
      l.offsets[o] = offset;
      l.counts[o] = count;
      l.instanceCounts[o] = instanceCount;
      l.baseInstances[o] = baseInstance;
      l.count += 1;
    }
  }

  function cullSegment(
    values: CullValues,
    segment: CullSegment,
    lodLevels: LodLevelsValue | undefined,
    cameraPlane: Plane3D,
    frustum: Frustum3D,
    isOccluded: ((s: Sphere3D) => boolean) | null,
    stats: GraphicsStats,
    wholeSegmentFallback: boolean,
    clipGhost = false,
    spheres?: () => Float32Array,
    spreads?: () => Float32Array,
  ): boolean {
    const drawCount = values.drawCount.ref.value;
    const instanceCount = values.instanceCount.ref.value;
    if (drawCount === 0 || instanceCount === 0) return false;

    const { first, offset, instanceBase } = segment;
    const [minDistance, maxDistance] = getLodDistances(values.uLod.ref.value, layerScale, ownRange);
    const hasLod = minDistance !== 0 || maxDistance !== 0;

    const levelCount = setLevelDraws(lodLevels, drawCount);
    const ranges = lodLevels?.ranges === true;
    const byPart = hasLevelBandByPart(lodLevels);
    // an instance's distance spread by its placement (`LevelSpread`), a cell across a level's
    // widened boundary tested one by one, each instance at its own level (`spreads`)
    const spread = levelsSpread && !!lodLevels && spreads !== undefined;
    const clip = getCullClipObjects(values);

    if (!hasInstanceCells(values)) {
      if (!wholeSegmentFallback) return false;

      // no instance grid for this segment, cull it as a whole
      const b = getCullBoundingSphere(values);
      const d = p3distanceToPoint(cameraPlane, b.center);
      if (hasLod && (d + b.radius < minDistance || d - b.radius > maxDistance)) {
        if (isTimingMode) stats.culled.lod += instanceCount;
        return true;
      }
      if (!f3intersectsSphere3D(frustum, b)) {
        if (isTimingMode) stats.culled.frustum += instanceCount;
        return true;
      }
      // clipped whole; the ghost pass's (`clipGhost`) what the clip objects reach
      if (clip && Clip.classifySphere(clip, b) === (clipGhost ? Clip.SphereClass.None : Clip.SphereClass.All)) {
        return true;
      }
      if (isOccluded !== null && isOccluded(b)) {
        if (isTimingMode) stats.culled.occlusion += instanceCount;
        return true;
      }
      if (lodLevels) {
        // no per-cell distance to decimate by here, so draw full detail for
        // whichever level(s) match (keeps the level's uLod min/max
        // correct, matches the plain render path's full-detail draw for
        // ungridded objects, see the `hasInstanceCells` bail in createRenderable's cull)
        // levels of ranges (a mesh's): each its own indices, drawn by them here too; one instance's by its own factor
        // (a draw of another level runs all its vertices to drop them)
        const f = ranges && spread && instanceCount === 1 ? spreads()[0] : 0;
        for (let j = 0, jl = lodLevels.length; j < jl; ++j) {
          if (f > 0) {
            if ((d + b.radius) * f < levelMin[j] || (d - b.radius) * f > levelMax[j]) continue;
          } else if (d + b.radius < lodMin[j] || d - b.radius > lodMax[j]) continue;
          if (ranges) emitLevel(j, first, offset, lodCount[j], instanceCount, instanceBase);
          else emit(list[j], first, offset, drawCount, instanceCount, instanceBase);
        }
      } else {
        emit(list[0], first, offset, drawCount, instanceCount, instanceBase);
      }
      return true;
    }

    // the grid as drawn: moved by a transient transform
    const cullGrid = getCullGrid(values);
    const { cellOffsets, cellSpheres, batchOffsets, batchSpheres, batchCount, batchSize } = cullGrid;
    const checkCellOccludedDistance = 2 * batchSize;
    const clipClasses = clip
      ? getGridClipClasses(cullGrid, clip, values.clipObjects!.ref.version, getCullClipShrink(values))
      : undefined;
    setCullPlanes(frustum, cameraPlane);

    /**
     * a cell's `count` instances from `begin`, its sphere from `dMin` to `dMax` of the camera, at their levels;
     * `contained` in the frustum whole
     */
    const emitCell = (begin: number, count: number, dMin: number, dMax: number, contained: boolean) => {
      let reached = 0;
      if (lodLevels) {
        for (let j = 0; j < levelCount; ++j) if (dMax >= lodMin[j] && dMin <= lodMax[j]) reached++;
      }
      // one by one where the cell is not within the distance range or one level of ranges: its instances past them
      // are not drawn (a draw's vertices run to be dropped: `cull_level_instance`), each at its one level as a cap's
      // (`cutSegment`); `spheres` the instances' as drawn
      if (
        spheres !== undefined &&
        count <= CellByInstanceMax &&
        ((hasLod && (dMin < minDistance || dMax > maxDistance)) ||
          ((ranges || (spread && count <= SpreadCellPerLevel * reached)) && reached > 1))
      ) {
        const sp = spheres();
        const sf = spread ? spreads!() : undefined;
        if (sf && !ranges) {
          for (let j = 0; j < levelCount; ++j) {
            const n = list[j].count;
            spreadCounts[j] = n;
            spreadLasts[j] = n > 0 ? list[j].instanceCounts[n - 1] : 0;
          }
        }
        for (let i = begin, il = begin + count; i < il; ++i) {
          const x = sp[i * 4];
          const y = sp[i * 4 + 1];
          const z = sp[i * 4 + 2];
          const r = sp[i * 4 + 3];
          const d = cullCameraDistance(x, y, z);
          if (hasLod && (d + r < minDistance || d - r > maxDistance)) continue;
          if (!contained && !intersectsCullFrustum(x, y, z, r)) continue;
          if (!lodLevels) {
            emit(list[0], first, offset, drawCount, 1, instanceBase + i);
            continue;
          }
          const nearest = d - r > 0 ? d - r : 0;
          const margin = CutLevelMargin * (nearest + r);
          // by each part's distance at every level its extent reaches, else at its nearest point's
          const reach = byPart ? d + r : nearest;
          // its distance spread by its own factor (the vertex stage's, `assign_lod_factor`)
          const f = sf ? sf[i] : 1;
          for (let j = 0; j < levelCount; ++j) {
            if (ranges && sf) {
              if (lodCount[j] === 0 || reach * f < levelMin[j] - margin * f || nearest * f > levelMax[j] + margin * f) {
                continue;
              }
            } else if (ranges) {
              if (lodCount[j] === 0 || reach < lodMin[j] - margin || nearest > lodMax[j] + margin) continue;
            } else if (sf) {
              if ((d + r) * f < levelMin[j] || (d - r) * f > levelMax[j]) continue;
            } else if (d + r < lodMin[j] || d - r > lodMax[j]) continue;
            emitLevel(j, first, offset, lodCount[j], 1, instanceBase + i);
          }
        }
        // levels of ranges always one by one: a draw of another level runs all its vertices to drop them
        if (!sf || ranges) return;
        // by the spread kept where no more entries than the cell whole: an instance's level is random by its factor,
        // its runs broken at about every instance, and without multi-draw an entry is a draw call; else the cell
        // whole at every level its spread reaches, the vertex stage deciding
        let entries = 0;
        for (let j = 0; j < levelCount; ++j) entries += list[j].count - spreadCounts[j];
        if (entries <= reached) return;
        for (let j = 0; j < levelCount; ++j) {
          const n = (list[j].count = spreadCounts[j]);
          if (n > 0) list[j].instanceCounts[n - 1] = spreadLasts[j];
        }
      }
      if (lodLevels) {
        for (let j = 0; j < levelCount; ++j) {
          if (dMax < lodMin[j] || dMin > lodMax[j]) continue;
          emitLevel(j, first, offset, lodCount[j], count, instanceBase + begin);
        }
      } else {
        emit(list[0], first, offset, drawCount, count, instanceBase + begin);
      }
    };

    for (let k = 0; k < batchCount; ++k) {
      // batchCell is serial after the grid reorder, cells of a batch are consecutive
      const cBegin = batchOffsets[k];
      const cEnd = batchOffsets[k + 1];
      const cCount = cEnd - cBegin;
      if (cCount === 0) continue;

      const bx = batchSpheres[k * 4];
      const by = batchSpheres[k * 4 + 1];
      const bz = batchSpheres[k * 4 + 2];
      const br = batchSpheres[k * 4 + 3];
      const bd = cullCameraDistance(bx, by, bz);
      if (hasLod && (bd + br < minDistance || bd - br > maxDistance)) {
        if (isTimingMode) {
          stats.culled.lod += cellOffsets[cEnd] - cellOffsets[cBegin];
        }
        continue;
      }
      if (!intersectsCullFrustum(bx, by, bz, br)) {
        if (isTimingMode) {
          stats.culled.frustum += cellOffsets[cEnd] - cellOffsets[cBegin];
        }
        continue;
      }
      if (isOccluded !== null && isOccluded(s3fromArray(s, batchSpheres, k * 4))) {
        if (isTimingMode) {
          stats.culled.occlusion += cellOffsets[cEnd] - cellOffsets[cBegin];
        }
        continue;
      }
      // clipped whole; its cells tested only where the batch reaches a clip object's surface. The ghost pass
      // (`clipGhost`): what the clip objects reach, clipped whole or cut
      let clipCells = false;
      if (clipClasses) {
        const c = clipClasses.batches[k];
        if (c === (clipGhost ? Clip.SphereClass.None : Clip.SphereClass.All)) continue;
        clipCells = c === Clip.SphereClass.Some;
      }

      if (cCount === 1) {
        // single-cell batch: cell sphere equals batch sphere by construction
        // (see calcTopGrid), re-testing it per-cell would be redundant
        const begin = cellOffsets[cBegin];
        const count = cellOffsets[cBegin + 1] - begin;
        if (count === 0) continue;

        emitCell(begin, count, bd - br, bd + br, false);
        continue;
      }

      // cells of a fully contained batch don't need frustum tests
      const batchContained = containedInCullFrustum(bx, by, bz, br);

      // a contained batch drawn by its cells as a whole: its instances at once, without testing each cell (the
      // cells' instances are consecutive, `emit` joins them all the same); where no cell tests occlusion or clipping
      // and the batch lies within the distance range and one level alone (each cell lies within the batch's sphere)
      if (batchContained && !clipCells && (isOccluded === null || bd - br >= checkCellOccludedDistance)) {
        const dMin = bd - br;
        const dMax = bd + br;
        if (!hasLod || (dMin >= minDistance && dMax <= maxDistance)) {
          let level = lodLevels ? -1 : 0;
          if (lodLevels) {
            for (let j = 0; j < levelCount; ++j) {
              if (dMax < lodMin[j] || dMin > lodMax[j]) continue;
              // overlaps a second level, or not within the one
              if (level !== -1 || dMin < lodMin[j] || dMax > lodMax[j]) {
                level = -2;
                break;
              }
              level = j;
            }
          }
          if (level >= 0) {
            const begin = cellOffsets[cBegin];
            const count = cellOffsets[cEnd] - begin;
            if (count > 0) {
              if (lodLevels) emitLevel(level, first, offset, lodCount[level], count, instanceBase + begin);
              else emit(list[level], first, offset, drawCount, count, instanceBase + begin);
            }
            continue;
          }
        }
      }

      for (let c = cBegin; c < cEnd; ++c) {
        const begin = cellOffsets[c];
        const end = cellOffsets[c + 1];
        const count = end - begin;
        if (count === 0) continue;

        const x = cellSpheres[c * 4];
        const y = cellSpheres[c * 4 + 1];
        const z = cellSpheres[c * 4 + 2];
        const r = cellSpheres[c * 4 + 3];
        const d = cullCameraDistance(x, y, z);
        if (hasLod && (d + r < minDistance || d - r > maxDistance)) {
          if (isTimingMode) stats.culled.lod += count;
          continue;
        }
        if (!batchContained && !intersectsCullFrustum(x, y, z, r)) {
          if (isTimingMode) stats.culled.frustum += count;
          continue;
        }
        if (clipCells && clipClasses!.cells[c] === (clipGhost ? Clip.SphereClass.None : Clip.SphereClass.All)) continue;
        if (
          isOccluded !== null &&
          d - r < checkCellOccludedDistance &&
          isOccluded(s3fromArray(s, cellSpheres, c * 4))
        ) {
          if (isTimingMode) stats.culled.occlusion += count;
          continue;
        }

        emitCell(begin, count, d - r, d + r, batchContained);
      }
    }
    return true;
  }

  function fullSegment(values: CullValues, segment: CullSegment, lodLevels: LodLevelsValue | undefined) {
    const drawCount = values.drawCount.ref.value;
    const instanceCount = values.instanceCount.ref.value;
    if (drawCount === 0 || instanceCount === 0) return;

    if (lodLevels) {
      // every level's draw of every instance: the vertex stage drops those not a level's
      const levelCount = setLevelDraws(lodLevels, drawCount);
      for (let j = 0; j < levelCount; ++j) {
        emitLevel(j, segment.first, segment.offset, lodCount[j], instanceCount, segment.instanceBase);
      }
    } else {
      emit(list[0], segment.first, segment.offset, drawCount, instanceCount, segment.instanceBase);
    }
  }

  function markedSegment(
    values: CullValues,
    segment: CullSegment,
    lodLevels: LodLevelsValue | undefined,
    counts: Uint32Array,
    positions: Uint32Array,
    transforms: InstanceTransforms,
    sphere: Sphere3D,
    cameraPlane: Plane3D,
    frustum: Frustum3D,
  ) {
    const drawCount = values.drawCount.ref.value;
    const instanceCount = values.instanceCount.ref.value;
    if (drawCount === 0 || instanceCount === 0) return;

    const { first, offset, instanceBase } = segment;
    const [minDistance, maxDistance] = getLodDistances(values.uLod.ref.value, layerScale, ownRange);
    const hasLod = minDistance !== 0 || maxDistance !== 0;
    // gridless segments are drawn at full detail at their levels (`cullSegment`)
    const gridless = !hasInstanceCells(values) && !lodLevels?.ranges;
    const levelCount = setLevelDraws(lodLevels, drawCount);
    setCullPlanes(frustum, cameraPlane);
    // as drawn: the transient transform after the instances'
    const o = values.uObjectTransform?.ref.value;
    const moved = !!o && !Mat4.isIdentity(o);
    const objectScale = moved ? Mat4.getMaxScaleOnAxis(o) : 1;
    // by id: a scan of the counts, the marked ones looked up
    for (let id = 0, il = Math.min(instanceCount, counts.length); id < il; ++id) {
      if (counts[id] === 0) continue;
      const k = positions[id];
      // the marked instances alone, so one at a time by the encoding
      InstanceTransforms.getPoint(transforms, k, sphere.center, markedCenter);
      let x = markedCenter[0];
      let y = markedCenter[1];
      let z = markedCenter[2];
      if (moved) {
        const ox = o[0] * x + o[4] * y + o[8] * z + o[12];
        const oy = o[1] * x + o[5] * y + o[9] * z + o[13];
        z = o[2] * x + o[6] * y + o[10] * z + o[14];
        x = ox;
        y = oy;
      }
      const r = sphere.radius * InstanceTransforms.getMaxScale(transforms, k) * objectScale;
      if (!intersectsCullFrustum(x, y, z, r)) continue;
      const d = cullCameraDistance(x, y, z);
      if (hasLod && (d + r < minDistance || d - r > maxDistance)) continue;
      if (lodLevels) {
        for (let j = 0; j < levelCount; ++j) {
          if (d + r < lodMin[j] || d - r > lodMax[j]) continue;
          if (gridless) emit(list[j], first, offset, drawCount, 1, instanceBase + k);
          else emitLevel(j, first, offset, lodCount[j], 1, instanceBase + k);
        }
      } else {
        emit(list[0], first, offset, drawCount, 1, instanceBase + k);
      }
    }
  }

  function cutSegment(
    values: CullValues,
    segment: CullSegment,
    lodLevels: LodLevelsValue | undefined,
    spheres: Float32Array,
    cut: InstanceCut,
    inView: boolean,
    own?: MemberGrid,
    spreads?: () => Float32Array,
  ) {
    const drawCount = values.drawCount.ref.value;
    const instanceCount = values.instanceCount.ref.value;
    if (drawCount === 0 || instanceCount === 0) return;

    const { first, offset, instanceBase } = segment;
    const [minDistance, maxDistance] = getLodDistances(values.uLod.ref.value, layerScale, ownRange);
    const hasLod = minDistance !== 0 || maxDistance !== 0;
    const gridless = !hasInstanceCells(values) && !lodLevels?.ranges;
    const levelCount = setLevelDraws(lodLevels, drawCount);
    if (lodLevels?.ranges) {
      // drawn at none of its levels (a level that is a geometry of its own, another drawn in its place): no instance
      // of it looked at
      let drawn = false;
      for (let j = 0; j < levelCount && !drawn; ++j) drawn = lodCount[j] > 0;
      if (!drawn) return;
    }
    setCullPlanes(cut.frustum, cut.plane);
    const px = cullPlanes[24];
    const py = cullPlanes[25];
    const pz = cullPlanes[26];
    const pw = cullPlanes[27];
    const { clipObjects, clipIndex, distance } = cut;
    const exact = lodLevels?.ranges === true;
    // each instance at the level of its own factor (`LevelSpread`); none known: every level the spread reaches
    const sf = exact && levelsSpread && spreads ? spreads() : undefined;
    const byPart = hasLevelBandByPart(lodLevels);
    // a member's own grid: its slots' instances (`MemberGrid.order`), else the slots are the instances
    const order = own?.order;
    const cutInstance = (slot: number) => {
      const k = order ? order[slot] : slot;
      const i = k * 4;
      const x = spheres[i];
      const y = spheres[i + 1];
      const z = spheres[i + 2];
      const r = spheres[i + 3];
      const d = px * x + py * y + pz * z + pw;
      if (clipObjects) {
        Vec3.set(cutSphere.center, x, y, z);
        cutSphere.radius = r;
        if (!Clip.canIntersectSphere(clipObjects, clipIndex, cutSphere)) return;
      } else if (d - r >= distance || d + r < distance) return;
      if (inView && !intersectsCullFrustum(x, y, z, r)) return;
      if (hasLod && (d + r < minDistance || d - r > maxDistance)) return;
      if (lodLevels) {
        // levels of ranges: the one level the vertex stage draws the instance at (by its sphere's nearest point,
        // `cull_level_instance`; within a margin for the numbers' difference), not every level its sphere reaches:
        // the others' draws would run their vertices to drop them, of the instances nearest and finest
        const nearest = d - r > 0 ? d - r : 0;
        const margin = CutLevelMargin * (nearest + r);
        // by each part's distance every level its extent reaches (`hasLevelBandByPart`)
        const reach = byPart ? d + r : nearest;
        for (let j = 0; j < levelCount; ++j) {
          if (sf) {
            if (
              lodCount[j] === 0 ||
              reach * sf[k] < levelMin[j] - margin * sf[k] ||
              nearest * sf[k] > levelMax[j] + margin * sf[k]
            ) {
              continue;
            }
          } else if (exact) {
            if (lodCount[j] === 0 || reach < lodMin[j] - margin || nearest > lodMax[j] + margin) continue;
          } else if (d + r < lodMin[j] || d - r > lodMax[j]) continue;
          if (gridless) emit(list[j], first, offset, drawCount, 1, instanceBase + k);
          else emitLevel(j, first, offset, lodCount[j], 1, instanceBase + k);
        }
      } else {
        emit(list[0], first, offset, drawCount, 1, instanceBase + k);
      }
    };
    /** whether the surface may cut an instance in the sphere (a batch's, a cell's) that is drawn */
    const cutsWithin = (x: number, y: number, z: number, r: number) => {
      if (clipObjects) {
        Vec3.set(cutSphere.center, x, y, z);
        cutSphere.radius = r;
        if (!Clip.canIntersectSphere(clipObjects, clipIndex, cutSphere)) return false;
      } else {
        const d = px * x + py * y + pz * z + pw;
        if (d - r >= distance || d + r < distance) return false;
      }
      return !inView || intersectsCullFrustum(x, y, z, r);
    };
    // the cut in a grid: by its batches and cells (their spheres hold their instances', which are consecutive), those
    // at the surface (`inView`: and in the frustum); every level's object of a list walks its copies; a grid not built
    // yet (a member culled on the GPU keeps its pending one) holds no batches: every instance
    const grid = own?.grid ?? (hasInstanceCells(values) ? getCullGrid(values) : undefined);
    if (grid && grid.batchCount > 0) {
      const { cellOffsets, cellSpheres, batchOffsets, batchSpheres, batchCount } = grid;
      for (let b = 0; b < batchCount; ++b) {
        const cBegin = batchOffsets[b];
        const cEnd = batchOffsets[b + 1];
        if (cEnd === cBegin) continue;
        const o = b * 4;
        if (!cutsWithin(batchSpheres[o], batchSpheres[o + 1], batchSpheres[o + 2], batchSpheres[o + 3])) continue;
        for (let c = cBegin; c < cEnd; ++c) {
          const begin = cellOffsets[c];
          const end = cellOffsets[c + 1];
          if (end === begin) continue;
          if (cEnd - cBegin > 1) {
            const e = c * 4;
            if (!cutsWithin(cellSpheres[e], cellSpheres[e + 1], cellSpheres[e + 2], cellSpheres[e + 3])) continue;
          }
          for (let k = begin; k < end; ++k) cutInstance(k);
        }
      }
      return;
    }
    // every instance, a few of them cut
    for (let k = 0; k < instanceCount; ++k) cutInstance(k);
  }

  // an expanded object's poses (`expandedSegment`): the levels each is drawn at (a bit a level), the poses a level
  let poseLevels = new Uint8Array(0);
  /** the poses seen (`poseLevels` theirs) */
  let poseIds = new Uint32Array(0);
  const levelPoses: number[] = [];
  const levelCursors: number[] = [];
  const pose = Sphere3D();
  const poseTransform = Mat4();
  const copyRange: [number, number] = [0, 0];
  const levelFrom: number[] = [];
  const levelTo: number[] = [];

  function expandedSegment(
    values: CullValues,
    lodLevels: LodLevelsValue | undefined,
    expansion: InstanceExpansion,
    lod: LodView,
    cameraPlane: Plane3D | undefined,
    frustum: Frustum3D | undefined,
    isOccluded: ((s: Sphere3D) => boolean) | null,
    stats: GraphicsStats | undefined,
    clipGhost: boolean,
    order: Uint32Array,
  ) {
    const drawCount = values.drawCount.ref.value;
    const n = values.instanceCount.ref.value;
    const { count, spheres } = expansion;
    const levelCount = lodLevels ? lodLevels.length : 1;
    for (let j = 0; j < levelCount; ++j) levelPoses[j] = 0;
    setLevelDraws(lodLevels, drawCount);
    // without a view the template whole: its coarse levels' objects none
    if (drawCount === 0 || n === 0 || count === 0 || (!frustum && expansion.level !== 0)) {
      return { order, count: 0, shared: undefined, sharedCount: 0 };
    }
    if (poseLevels.length < count) {
      poseLevels = new Uint8Array(count);
      poseIds = new Uint32Array(count);
    }

    const [minDistance, maxDistance] = getLodDistances(values.uLod.ref.value, layerScale, ownRange);
    const hasLod = minDistance !== 0 || maxDistance !== 0;
    const clip = frustum ? getCullClipObjects(values) : undefined;
    const shrink = clip ? getCullClipShrink(values) : 0;
    const objectTransform = values.uObjectTransform?.ref.value;
    const moved = !!objectTransform && !Mat4.isIdentity(objectTransform);
    if (moved) Mat4.copy(poseTransform, objectTransform);
    const scale = moved ? Mat4.getMaxScaleOnAxis(poseTransform) : 1;
    if (frustum) setCullPlanes(frustum, cameraPlane!);
    const all = lodLevels ? (1 << levelCount) - 1 : 1;
    // the copies in the view by their template's sphere, by coarse level: shared by the template's objects, an object
    // tests those at its level alone
    const buckets = frustum
      ? getCopyBuckets(
          expansion.copies,
          cameraPlane!,
          frustum,
          lod,
          moved ? poseTransform : undefined,
          getLodLevelsBase(lodLevels),
        )
      : undefined;
    const level = expansion.level;
    const first = buckets ? buckets.offsets[level] : 0;
    const last = buckets ? buckets.offsets[level + 1] : count;

    // neither clipped nor occluded: a level's copies a slice of its bucket (by distance), those within the object's
    // reach of the level's distances, not a pass over the copies an object (a template's objects each over its
    // copies: targets times copies); a superset of its spheres' (the vertex stage drops an instance outside them)
    if (buckets && !clip && isOccluded === null) {
      const reach = getCopyReach(expansion) * scale;
      const { distances, order: sorted } = buckets;
      const min = hasLod ? minDistance : -Infinity;
      const max = hasLod ? maxDistance : Infinity;
      let total = 0;
      for (let j = 0; j < levelCount; ++j) {
        const lo = lodLevels ? Math.max(min, lodMin[j]) : min;
        const hi = lodLevels ? Math.min(max, lodMax[j]) : max;
        getCopyRange(distances, first, last, lo, hi, reach, copyRange);
        levelFrom[j] = copyRange[0];
        levelTo[j] = copyRange[1];
        total += copyRange[1] - copyRange[0];
      }
      // by a view of a version: the template's order (`getCopyOrderImage`, by the view and the transform: a moved
      // representation's objects moved alike) a level's draws read from its slice, not a copy of them an object (a
      // texture's upload each a frame: hundreds of objects a template)
      if (lod.version > 0) {
        for (let j = 0; j < levelCount; ++j) {
          const l = list[j];
          ValueCell.updateIfChanged(l.uniforms[l.uniforms.length - 1][1] as ValueCell<number>, levelFrom[j]);
          const seen = levelTo[j] - levelFrom[j];
          if (seen > 0) {
            if (lodLevels) emitLevel(j, 0, 0, lodCount[j], n * seen, 0);
            else emit(l, 0, 0, drawCount, n * seen, 0);
          }
        }
        const shared = getCopyOrderImage(expansion.copies);
        return { order, count: total, shared, sharedCount: last };
      }
      if (order.length < total) order = new Uint32Array(Math.max(total, (total * 3) >> 1));
      let cursor = 0;
      for (let j = 0; j < levelCount; ++j) {
        const l = list[j];
        ValueCell.updateIfChanged(l.uniforms[l.uniforms.length - 1][1] as ValueCell<number>, cursor);
        const seen = levelTo[j] - levelFrom[j];
        if (seen > 0) {
          if (lodLevels) emitLevel(j, 0, 0, lodCount[j], n * seen, 0);
          else emit(l, 0, 0, drawCount, n * seen, 0);
          order.set(sorted.subarray(levelFrom[j], levelTo[j]), cursor);
        }
        cursor += seen;
      }
      return { order, count: total, shared: undefined, sharedCount: 0 };
    }

    let seenCount = 0;
    for (let b = first; b < last; ++b) {
      const i = buckets ? buckets.order[b] : b;
      if (!frustum) {
        poseIds[seenCount] = i;
        poseLevels[seenCount++] = all;
        for (let j = 0; j < levelCount; ++j) levelPoses[j] += 1;
        continue;
      }
      // read from the array (thousands of copies a target a frame); its frustum test its template's sphere's
      // (`getCopyBuckets`), a superset of the object's
      let x: number, y: number, z: number, r: number;
      if (moved) {
        transformSphereAt(pose, spheres, i, poseTransform, scale);
        x = pose.center[0];
        y = pose.center[1];
        z = pose.center[2];
        r = pose.radius;
      } else {
        const o = i * 4;
        x = spheres[o];
        y = spheres[o + 1];
        z = spheres[o + 2];
        r = spheres[o + 3];
      }
      const d = cullCameraDistance(x, y, z);
      if (hasLod && (d + r < minDistance || d - r > maxDistance)) {
        if (isTimingMode && stats) stats.culled.lod += n;
        continue;
      }
      if (clip || isOccluded !== null) {
        if (!moved) s3fromArray(pose, spheres, i * 4);
        if (clip) {
          pose.radius = Math.max(0, r - shrink);
          const c = Clip.classifySphere(clip, pose);
          pose.radius = r;
          if (c === (clipGhost ? Clip.SphereClass.None : Clip.SphereClass.All)) continue;
        }
        if (isOccluded !== null && isOccluded(pose)) {
          if (isTimingMode && stats) stats.culled.occlusion += n;
          continue;
        }
      }
      let levels = 0;
      if (lodLevels) {
        for (let j = 0; j < levelCount; ++j) {
          if (d + r < lodMin[j] || d - r > lodMax[j]) continue;
          levels |= 1 << j;
          levelPoses[j] += 1;
        }
      } else {
        levels = 1;
        levelPoses[0] += 1;
      }
      if (levels === 0) continue;
      poseIds[seenCount] = i;
      poseLevels[seenCount++] = levels;
    }

    let total = 0;
    for (let j = 0; j < levelCount; ++j) {
      const l = list[j];
      ValueCell.updateIfChanged(l.uniforms[l.uniforms.length - 1][1] as ValueCell<number>, total);
      levelCursors[j] = total;
      const seen = levelPoses[j];
      if (seen > 0) {
        if (lodLevels) emitLevel(j, 0, 0, lodCount[j], n * seen, 0);
        else emit(l, 0, 0, drawCount, n * seen, 0);
      }
      total += seen;
    }
    if (order.length < total) order = new Uint32Array(Math.max(total, (total * 3) >> 1));
    for (let k = 0; k < seenCount; ++k) {
      const levels = poseLevels[k];
      for (let j = 0; j < levelCount; ++j) if (levels & (1 << j)) order[levelCursors[j]++] = poseIds[k];
    }
    return { order, count: total, shared: undefined, sharedCount: 0 };
  }

  return { list, prepare, append: emit, cullSegment, fullSegment, markedSegment, cutSegment, expandedSegment };
}

/**
 * At most one marked instance per this many instances (times the levels, each drawn at all) for the marked instances
 * to be drawn alone (`Renderable.renderMarked`): unculled, they are to be fewer than what culling leaves
 */
export const MarkedInstanceShare = 4;

/**
 * Whether `marked` instances drawn at `levelCount` levels each are few against `instanceCount`
 * (`MarkedInstanceShare`)
 */
export function isMarkedFew(marked: number, levelCount: number, instanceCount: number) {
  return marked * Math.max(1, levelCount) * MarkedInstanceShare <= instanceCount;
}

/**
 * The draw version of the marking mask (`Renderable.markedDrawVersion`): the marked lists' (`marked`) odd, the main
 * lists' (`drawVersion`) even, so that a switch between them is a change
 */
export function getMarkedDrawVersion(marked: boolean, markedVersion: number, drawVersion: number) {
  return marked ? markedVersion * 2 + 1 : drawVersion * 2;
}

/**
 * The draw position of each instance id (the inverse of `aInstance`, whose ids the instance grid reorders), kept while
 * the cell's value and version stay
 */
export function createInstancePositions() {
  let array: Uint32Array | undefined;
  let version = -1;
  let positions = new Uint32Array(0);
  return (instances: ValueCell<Uint32Array>, count: number) => {
    const a = instances.ref.value;
    if (a !== array || instances.ref.version !== version || positions.length < count) {
      if (positions.length < count) positions = new Uint32Array(count);
      for (let k = 0; k < count; ++k) positions[a[k]] = k;
      array = a;
      version = instances.ref.version;
    }
    return positions;
  };
}

/**
 * What the marked lists were built from (`Renderable.renderMarked`): cell versions and the view (`LodView.version`, 0:
 * unknown, built anew), compared in place
 */
export function createMarkedKey() {
  const versions: number[] = [];
  let index = 0;
  let same = false;
  return {
    begin(lod: LodView) {
      index = 0;
      same = lod.version !== 0 && versions.length > 0;
      this.add(lod.version);
    },
    add(version: number) {
      if (versions[index] !== version) {
        versions[index] = version;
        same = false;
      }
      index += 1;
    },
    isSame() {
      return same;
    },
    /** nothing built: the next `begin` builds anew */
    reset() {
      versions.length = 0;
    },
  };
}

type GraphicsRenderableValues = RenderableValues & BaseValues;

/**
 * What a cull read, to skip the next with the same (still frames redo every object's culling otherwise): the view's
 * version (`LodView.version`, the renderer compares the view once per update) and the versions of the culled values'
 * cells. Not for an occlusion test (its levels change between frames), not after a cull with one, whatever the next is
 * culled by (its lists lack what was hidden then), nor in timing mode (the culled counts are per frame); `invalidate`
 * where the lists changed otherwise (`uncull`)
 */
export function createCullView() {
  let viewVersion = 0;
  const versions: number[] = [];
  let valid = false;
  return {
    /** whether the last cull was of this view, whatever changed since (a frame culls a view once) */
    isOf: (lod: LodView) => lod.version === viewVersion,
    /** whether a cull with these would cull as the last did */
    isSame(lod: LodView, isOccluded: unknown, cells: readonly (ValueCell<unknown> | undefined)[]) {
      if (!valid || lod.version === 0 || lod.version !== viewVersion || isOccluded !== null || isTimingMode)
        return false;
      for (let i = 0, il = cells.length; i < il; ++i) if ((cells[i]?.ref.version ?? -1) !== versions[i]) return false;
      return true;
    },
    /** as a cull with these begins */
    set(lod: LodView, isOccluded: unknown, cells: readonly (ValueCell<unknown> | undefined)[]) {
      viewVersion = lod.version;
      valid = isOccluded === null;
      if (!valid) return;
      versions.length = cells.length;
      for (let i = 0, il = cells.length; i < il; ++i) versions[i] = cells[i]?.ref.version ?? -1;
    },
    invalidate() {
      valid = false;
    },
  };
}

/**
 * A renderable's culled lists, their levels' uniforms and caches: of the visible passes, or of the ghost pass
 * (`clipGhost`), so that neither rewrites the other's every frame
 */
export function createCullListSet() {
  return {
    mdb: createSegmentedMdbList(),
    cullView: createCullView(),
    cullEnabled: false,
    lastCullFrame: undefined as Frame | undefined,
    drawVersion: 0,
    /**
     * an expanded object's poses seen by the last cull, by level (`expandedSegment`): its own, or its template's
     * (`shared`, at the image's version `sharedVersion`)
     */
    poses: {
      order: new Uint32Array(0) as Uint32Array,
      count: 0,
      version: 0,
      shared: undefined as TextureImage<Float32Array> | undefined,
      sharedVersion: -1,
    },
  };
}

/** The cells of `values` culling reads (`createCullView`) */
export function getCullCells(values: CullValues): (ValueCell<unknown> | undefined)[] {
  return [
    values.drawCount,
    values.instanceCount,
    values.uLod,
    values.instanceGrid,
    values.boundingSphere,
    values.lodLevels,
    values.dClipObjects,
    values.dClipping,
    values.clipObjects,
    values.dClipVariant,
    values.invariantBoundingSphere,
    values.uObjectTransform,
  ];
}

export function createRenderable<T extends GraphicsRenderableValues>(
  renderItem: GraphicsRenderItem,
  values: T,
  state: RenderableState,
  /** the instances' data in storage (`instance-storage.ts`): synced on updates, destroyed with the renderable */
  storage?: { sync(): void; destroy(): void },
): Renderable<T> {
  const id = getNextRenderableId();

  const clipInfo = createClipInfoCache(values);
  let programVersion = 0;
  // the lists of the visible passes and of the ghost pass (`clipGhost`): each with its own levels' uniforms, so that
  // neither rewrites the other's every frame; drawn from the set of the last cull
  const visibleSet = createCullListSet();
  const ghostSet = createCullListSet();
  let set = visibleSet;
  const getSet = (clipGhost: boolean | undefined) => (clipGhost ? ghostSet : visibleSet);
  // a version a set, from one counter (as `MergedRenderable`'s)
  const drawVersions = createDrawVersionCounter();
  const appendDrawKey = (out: DrawKey) => {
    DrawKey.add(out, set.cullEnabled ? 1 : 0);
    if (set.cullEnabled) appendMdbDrawKey(set.mdb.list, out);
  };
  const getVisibleDrawVersion = createDrawVersion(appendDrawKey, drawVersions);
  const getGhostDrawVersion = createDrawVersion(appendDrawKey, drawVersions);
  const getDrawVersion = () => (set === ghostSet ? getGhostDrawVersion() : getVisibleDrawVersion());
  visibleSet.drawVersion = ghostSet.drawVersion = getDrawVersion();
  // the cells culling reads every frame, resolved once: values objects have too many keys for fast named reads (the
  // cells stay, updates replace their values)
  const cullValues: CullValues = {
    drawCount: values.drawCount,
    instanceCount: values.instanceCount,
    uLod: values.uLod,
    instanceGrid: values.instanceGrid,
    instanceCellSize: values.instanceCellSize,
    boundingSphere: values.boundingSphere,
    lodLevels: values.lodLevels,
    dClipObjects: values.dClipObjects,
    dClipping: values.dClipping,
    clipObjects: values.clipObjects,
    dClipVariant: values.dClipVariant,
    invariantBoundingSphere: values.invariantBoundingSphere,
    uObjectTransform: values.uObjectTransform,
  };

  // drawn by the poses of a list culled here (`instance-expansion.ts`): the view's draws a level each, the poses seen
  // written into `tCopyOrder` where drawn
  const expanded = isExpanded(values) ? values : undefined;
  const cullCells = getCullCells(cullValues);
  if (expanded) cullCells.push(expanded.instanceExpansion);

  /**
   * its band by each part's distance (`hasLevelBandByPart`), where its renderable has one: kept with its levels; merged,
   * its culler's (`CulledSchema`, a page store's stages)
   */
  const levelBand = (values as { dSegmented?: ValueCell<boolean> }).dSegmented?.ref.value
    ? undefined
    : (values as { dLevelBand?: ValueCell<boolean> }).dLevelBand;

  /** levels that are ranges of its indices (a mesh's, `LodLevelsValue.ranges`): never drawn by all of them */
  const hasLevelRanges = () => (cullValues.lodLevels?.ref.value as LodLevelsValue | undefined)?.ranges === true;

  // the counts, grid and indices the render item was last updated with: lists of newer ones would draw past its buffers.
  // Not the levels' cell: levels change without an update (which of them draw)
  const itemCells: readonly (ValueCell<unknown> | undefined)[] = [
    values.drawCount,
    values.instanceCount,
    values.instanceGrid,
    (values as { elements?: ValueCell<unknown> }).elements,
  ];
  const itemVersions = itemCells.map(() => -1);
  /** whether its levels then were ranges of its indices */
  let itemRanges = false;
  /** the counts and levels then, of a list for its buffers while its values are newer (`keepUntilUpdate`) */
  const itemValues = {
    ...cullValues,
    drawCount: ValueCell.create(0),
    instanceCount: ValueCell.create(0),
    lodLevels: ValueCell.create<unknown>(undefined),
  } satisfies CullValues;
  /** whether few enough instances to draw at every level (`EveryLevelInstances`), or none told apart by cells */
  let isEveryLevel = false;
  function setItemValues() {
    for (let i = 0, il = itemCells.length; i < il; ++i) itemVersions[i] = itemCells[i]?.ref.version ?? -1;
    itemRanges = hasLevelRanges();
    if (!itemRanges) return;
    isEveryLevel = cullValues.instanceCount.ref.value <= EveryLevelInstances || !hasInstanceCells(cullValues);
    ValueCell.updateIfChanged(itemValues.drawCount, cullValues.drawCount.ref.value);
    ValueCell.updateIfChanged(itemValues.instanceCount, cullValues.instanceCount.ref.value);
    ValueCell.updateIfChanged(itemValues.lodLevels, cullValues.lodLevels!.ref.value);
  }
  setItemValues();
  function isItemCurrent() {
    for (let i = 0, il = itemCells.length; i < il; ++i) {
      if ((itemCells[i]?.ref.version ?? -1) !== itemVersions[i]) return false;
    }
    return true;
  }
  /**
   * `set` until the item is updated: drawn whole, by its own counts; where only lists draw it (the poses of an expanded
   * object, a level's range of indices) by the last ones, made for its buffers. Of few instances by the ranges of every
   * level, as `uncull`: the view may reach another level meanwhile (an isosurface's are objects of their own, each made
   * after the other), which the last lists lack
   */
  function keepUntilUpdate(lod: LodView) {
    set.cullView.invalidate();
    if (expanded) return;
    if (!itemRanges) {
      set.cullEnabled = false;
    } else if (isEveryLevel) {
      const lodLevels = set.mdb.prepare(itemValues.lodLevels, 1, false, lod);
      set.mdb.fullSegment(itemValues, ZeroCullSegment, lodLevels);
      set.cullEnabled = true;
    }
  }

  /** the poses `set`'s lists draw: culled by its view (all of them without one, `frustum` undefined) */
  function expand(
    lod: LodView,
    cameraPlane: Plane3D | undefined,
    frustum: Frustum3D | undefined,
    isOccluded: ((s: Sphere3D) => boolean) | null,
    stats: GraphicsStats | undefined,
    clipGhost: boolean,
  ) {
    const expansion = expanded!.instanceExpansion.ref.value;
    const lodLevels = set.mdb.prepare(cullValues.lodLevels, 1, false, lod, true);
    const { poses } = set;
    const seen = set.mdb.expandedSegment(
      cullValues,
      lodLevels,
      expansion,
      lod,
      cameraPlane,
      frustum,
      isOccluded,
      stats,
      clipGhost,
      poses.order,
    );
    poses.order = seen.order;
    poses.count = seen.count;
    poses.shared = seen.shared;
    poses.sharedVersion = seen.shared?.version ?? -1;
    poses.version += 1;
    // what a pick of the visible passes' draws tells its pose by (kept until the next cull)
    if (set === visibleSet) {
      expansion.seen.order = seen.shared ? seen.shared.array : poses.order;
      expansion.seen.count = seen.shared ? seen.sharedCount : poses.count;
    }
    set.cullEnabled = true;
  }
  /** the copies of `set`'s lists in `tCopyOrder` (the visible and the ghost passes' differ) */
  let posesLoaded: { set: unknown; version: number } = { set: undefined, version: -1 };
  /** the object's own order's image (`tCopyOrder` the template's where its lists read that) */
  let ownOrder = expanded?.tCopyOrder.ref.value;
  /**
   * Whether `from`'s lists can be drawn: their poses in `tCopyOrder`; not where they read their template's order of a
   * view since rewritten for another (`getCopyOrderImage`), then culled again by the next frame
   */
  function loadPoses(from: typeof set) {
    if (!expanded) return true;
    const { poses } = from;
    if (poses.shared && poses.shared.version !== poses.sharedVersion) {
      from.cullView.invalidate();
      from.lastCullFrame = undefined;
      return false;
    }
    if (posesLoaded.set === from && posesLoaded.version === poses.version) return true;
    if (poses.shared) {
      if (expanded.tCopyOrder.ref.value !== poses.shared) ValueCell.update(expanded.tCopyOrder, poses.shared);
    } else {
      ownOrder = writeCopyOrder(ownOrder, poses.order, poses.count);
      ValueCell.update(expanded.tCopyOrder, ownOrder);
    }
    posesLoaded = { set: from, version: poses.version };
    return true;
  }

  /** the instances' spheres as drawn (`setInstanceSpheres`), made where a cull looks at a cell's one by one */
  let instanceSpheres: Float32Array = new Float32Array(0);
  const instanceSpheresKey = [-1, -1, -1, -1, -1];
  const getInstanceSpheres = () => {
    const count = values.instanceCount.ref.value;
    const key = [
      values.aTransform.ref.version,
      values.aInstance.ref.version,
      values.uObjectTransform.ref.version,
      values.invariantBoundingSphere.ref.version,
      count,
    ];
    if (key.some((v, i) => v !== instanceSpheresKey[i])) {
      instanceSpheres = setInstanceSpheres(
        instanceSpheres,
        getObjectTransforms(values as unknown as TransformValues),
        count,
        values.invariantBoundingSphere.ref.value,
        values.uObjectTransform.ref.value,
      );
      for (let i = 0; i < key.length; ++i) instanceSpheresKey[i] = key[i];
    }
    return instanceSpheres;
  };

  /** the instances' factors on their distances (`setInstanceSpreads`), made where a cull looks at a cell's one by one */
  let instanceSpreads: Float32Array = new Float32Array(0);
  const instanceSpreadsKey = [-1, -1, -1, -1];
  /** the view's (`LodView.spread`), of the last `cull` */
  let viewSpread = 0;
  const getInstanceSpreads = () => {
    const count = values.instanceCount.ref.value;
    const key = [values.aTransform.ref.version, values.aInstance.ref.version, count, viewSpread];
    if (key.some((v, i) => v !== instanceSpreadsKey[i])) {
      instanceSpreads = setInstanceSpreads(
        instanceSpreads,
        getObjectTransforms(values as unknown as TransformValues),
        count,
        viewSpread,
      );
      for (let i = 0; i < key.length; ++i) instanceSpreadsKey[i] = key[i];
    }
    return instanceSpreads;
  };

  const cull = (
    cameraPlane: Plane3D,
    frustum: Frustum3D,
    isOccluded: ((s: Sphere3D) => boolean) | null,
    stats: GraphicsStats,
    frame: Frame,
    lod: LodView,
    clipGhost: boolean,
  ) => {
    set.cullEnabled = false;
    set.cullView.set(lod, isOccluded, cullCells);
    viewSpread = lod.spread;

    if (expanded) {
      expand(lod, cameraPlane, frustum, isOccluded, stats, clipGhost);
      if (!clipGhost) setMarkedView(cameraPlane, frustum, lod);
      set.lastCullFrame = frame;
      return;
    }

    if (cullValues.drawCount.ref.value === 0) return;
    if (cullValues.instanceCount.ref.value === 0) return;
    const grid = cullValues.instanceGrid.ref.value;
    // without a grid drawn whole, not by lists; but levels of ranges (a mesh's) by the range of the level its sphere
    // reaches: all its indices are every level's
    const cells = hasInstanceCells(cullValues);
    if (!cells && !hasLevelRanges()) return;

    const lodLevels = set.mdb.prepare(cullValues.lodLevels, cells ? grid.cellCount : 1, false, lod);
    set.mdb.cullSegment(
      cullValues,
      ZeroCullSegment,
      lodLevels,
      cameraPlane,
      frustum,
      isOccluded,
      stats,
      !cells,
      clipGhost,
      getInstanceSpheres,
      // rows composed in the shader (`instance-storage.ts`): no factors of the CPU's, the cells at every level
      storage ? undefined : getInstanceSpreads,
    );

    set.cullEnabled = true;
    if (!clipGhost) setMarkedView(cameraPlane, frustum, lod);
    set.lastCullFrame = frame;
  };

  // the marked instances alone (`renderMarked`), at the levels of the view of the last `cull`
  const markedMdb = createSegmentedMdbList();
  let markedLod: LodView | undefined;
  const markedPlane = Plane3D();
  const markedFrustum = Frustum3D();
  function setMarkedView(cameraPlane: Plane3D, frustum: Frustum3D, lod: LodView) {
    markedLod = lod;
    Plane3D.copy(markedPlane, cameraPlane);
    Frustum3D.copy(markedFrustum, frustum);
  }
  let markedUsed = false;
  const markedKey = createMarkedKey();
  const markedPositions = createInstancePositions();
  const getMarkedVersion = createDrawVersion((out) => appendMdbDrawKey(markedMdb.list, out));
  let markedVersion = 0;
  /** the marked lists for the markers and the view, where they are few (`isMarkedFew`) */
  function updateMarked() {
    const counts = values.markerInstanceCounts;
    const lod = markedLod;
    // as `cull` draws its lists: with a grid
    const culled =
      hasInstanceCells(cullValues) && cullValues.drawCount.ref.value > 0 && cullValues.instanceCount.ref.value > 0;
    // an expanded object's marked instances drawn by its view's lists (a marker an instance of every pose), as one's
    // waiting for its update
    if (!culled || !lod || !counts || expanded || !isItemCurrent()) {
      markedUsed = false;
      markedKey.reset();
      return;
    }
    markedKey.begin(lod);
    markedKey.add(values.tMarker.ref.version);
    markedKey.add(values.markerStatus.ref.version);
    markedKey.add(values.markedInstanceCount.ref.version);
    markedKey.add(counts.ref.version);
    markedKey.add(values.instanceCount.ref.version);
    markedKey.add(values.lodLevels?.ref.version ?? -1);
    // what the lists are built from: the draw count, the grid, the frustum test (moved by the object transform) and
    // the instances' positions
    for (let i = 0, il = cullCells.length; i < il; ++i) markedKey.add(cullCells[i]?.ref.version ?? -1);
    markedKey.add(values.aInstance.ref.version);
    markedKey.add(values.aTransform.ref.version);
    if (markedKey.isSame()) return;

    const lodLevels = cullValues.lodLevels?.ref.value as LodLevelsValue | undefined;
    const instanceCount = cullValues.instanceCount.ref.value;
    markedUsed = isMarkedFew(values.markedInstanceCount.ref.value, lodLevels?.length ?? 0, instanceCount);
    if (!markedUsed) return;
    const levels = markedMdb.prepare(cullValues.lodLevels, values.markedInstanceCount.ref.value, false, lod);
    markedMdb.markedSegment(
      cullValues,
      ZeroCullSegment,
      levels,
      counts.ref.value,
      markedPositions(values.aInstance, cullValues.instanceCount.ref.value),
      getObjectTransforms(values as unknown as TransformValues),
      values.invariantBoundingSphere.ref.value,
      markedPlane,
      markedFrustum,
    );
    markedVersion = getMarkedVersion();
  }

  return {
    id,
    materialId: renderItem.materialId,
    renderItem,
    values,
    state,

    cull: (
      cameraPlane: Plane3D,
      frustum: Frustum3D,
      isOccluded: ((s: Sphere3D) => boolean) | null,
      stats: GraphicsStats,
      frame: Frame,
      lod: LodView,
      clipGhost = false,
    ) => {
      set = getSet(clipGhost);
      // skip recomputation if this renderable was already culled for the view in the current frame (a pick may draw
      // another by it), or for the same view and data
      if (frame === set.lastCullFrame && set.cullView.isOf(lod)) {
        stats.cacheHits.cull++;
        return;
      }
      if (set.cullView.isSame(lod, isOccluded, cullCells)) {
        set.lastCullFrame = frame;
        stats.cacheHits.cull++;
        return;
      }
      if (isItemCurrent()) cull(cameraPlane, frustum, isOccluded, stats, frame, lod, clipGhost);
      else keepUntilUpdate(lod);
      set.drawVersion = getDrawVersion();
    },
    uncull: (lod: LodView, clipGhost = false) => {
      set = getSet(clipGhost);
      set.lastCullFrame = undefined;
      set.cullView.invalidate();
      if (!clipGhost) markedLod = undefined;
      if (!isItemCurrent()) {
        keepUntilUpdate(lod);
        set.drawVersion = getDrawVersion();
        return;
      }
      if (expanded) {
        // drawn by its every pose (its lists alone draw it expanded)
        expand(lod, undefined, undefined, null, undefined, clipGhost);
        set.drawVersion = getDrawVersion();
        return;
      }
      if (hasLevelRanges()) {
        // every level's range (`fullSegment`: the vertex stage draws an instance at one), by a list as a culled one's
        const lodLevels = set.mdb.prepare(cullValues.lodLevels, 1, false, lod);
        set.mdb.fullSegment(cullValues, ZeroCullSegment, lodLevels);
        set.cullEnabled = true;
        set.drawVersion = getDrawVersion();
        return;
      }
      if (!set.cullEnabled) return;
      set.cullEnabled = false;
      set.drawVersion = getDrawVersion();
    },
    getDrawnLists: () => (visibleSet.cullEnabled ? visibleSet.mdb.list : undefined),
    render: (variant: GraphicsRenderVariant, globals: GlobalBindings) => {
      // an expanded object not culled yet: none drawn (its lists alone draw it expanded)
      if (expanded && !set.cullEnabled) return;
      if (!loadPoses(set)) return;
      renderItem.render(variant, globals, set.cullEnabled ? set.mdb.list : undefined);
    },
    renderMarked: (variant: GraphicsRenderVariant, globals: GlobalBindings) => {
      updateMarked();
      const lists = visibleSet.cullEnabled ? visibleSet.mdb.list : undefined;
      if (expanded) {
        if (!lists || !loadPoses(visibleSet)) return;
      }
      renderItem.render(variant, globals, markedUsed ? markedMdb.list : lists);
    },
    prepareMarked: (cameraPlane: Plane3D, frustum: Frustum3D, lod: LodView) => {
      setMarkedView(cameraPlane, frustum, lod);
      updateMarked();
      return markedUsed;
    },
    get markedDrawVersion() {
      updateMarked();
      return getMarkedDrawVersion(markedUsed, markedVersion, visibleSet.drawVersion);
    },
    getClipInfo: clipInfo.get,
    getByteCount: () => renderItem.getByteCount(),
    getProgram: (variant: GraphicsRenderVariant) => renderItem.getProgram(variant),
    setTransparency: (transparency: Transparency) => {
      renderItem.setTransparency(transparency);
      programVersion += 1;
    },
    get programVersion() {
      return programVersion;
    },
    // of the visible passes' lists: draw lists record those
    get drawVersion() {
      return visibleSet.drawVersion;
    },
    update: () => {
      // never drawn from a pending grid: built and applied (`render-object.ts` `createRenderable`)
      if (values.instanceGrid) applyPendingGrid(values as unknown as InstanceGridValues);
      storage?.sync();
      if (levelBand) {
        ValueCell.updateIfChanged(
          levelBand,
          hasLevelBandByPart(cullValues.lodLevels?.ref.value as LodLevelsValue | undefined),
        );
      }
      renderItem.update();
      setItemValues();
      visibleSet.lastCullFrame = undefined;
      ghostSet.lastCullFrame = undefined;
      markedKey.reset();
    },
    dispose: () => {
      renderItem.destroy();
      storage?.destroy();
    },
  };
}

export type GraphicsRenderable = Renderable<GraphicsRenderableValues>;

//

export type ClipInfo = {
  objects: Clip.Objects;
  /** Planes of the plane-type clip objects, see `Clip.getPlane`, only for the pixel variant */
  readonly planes: Plane3D[];
  /** Indices of clip objects whose surface can intersect the bounding sphere, only for the pixel variant */
  readonly capIndices: number[];
};

export interface ClipInfoCache {
  /** Clip info, recomputed when any of its inputs changed, `undefined` if there are no clip objects */
  readonly get: () => ClipInfo | undefined;
}

function updateClipInfo(info: ClipInfo, values: BaseValues) {
  const { planes, capIndices } = info;
  const objects = values.clipObjects.ref.value;
  info.objects = objects;

  capIndices.length = 0;
  if (values.dClipVariant.ref.value !== 'pixel') return;

  const boundingSphere = getDrawnBoundingSphere(values);
  for (let i = 0; i < objects.count; ++i) {
    if (objects.type[i] === Clip.Type.plane) Clip.getPlane((planes[i] ??= Plane3D()), objects, i);
    if (Clip.canIntersectSphere(objects, i, boundingSphere)) capIndices.push(i);
  }
}

export function createClipInfoCache(values: BaseValues): ClipInfoCache {
  const cells: ValueCell<unknown>[] = [
    values.uClipObjectCount,
    values.dClipVariant,
    values.boundingSphere,
    values.uObjectTransform,
    values.clipObjects,
  ];
  const versions = cells.map(() => -1);

  const info: ClipInfo = {
    objects: values.clipObjects.ref.value,
    planes: [],
    capIndices: [],
  };

  function get(): ClipInfo | undefined {
    if (values.uClipObjectCount.ref.value === 0) return;

    let changed = false;
    for (let i = 0, il = cells.length; i < il; ++i) {
      const version = cells[i].ref.version;
      if (version !== versions[i]) {
        versions[i] = version;
        changed = true;
      }
    }
    if (changed) updateClipInfo(info, values);
    return info;
  }

  return { get };
}

//

export interface ComputeRenderable<T extends RenderableValues> {
  readonly id: number;
  readonly values: T;
  /** For pipeline requests (`resources.preparePipelines`) */
  readonly renderItem: ComputeRenderItem;

  render: () => void;
  update: () => void;
  dispose: () => void;
}

export function createComputeRenderable<T extends Values<RenderableSchema>>(
  renderItem: ComputeRenderItem,
  values: T,
): ComputeRenderable<T> {
  return {
    id: getNextRenderableId(),
    values,
    renderItem,

    render: () => {
      renderItem.getProgram('compute').finalize(true);
      renderItem.render('compute');
    },
    update: () => renderItem.update(),
    dispose: () => renderItem.destroy(),
  };
}
