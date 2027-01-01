/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { KernelCode, StorageBufferSpec } from '../compute.js';
import { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';
import { Vec2 } from '@molstar/core/math/linear-algebra/3d/vec2';
import { ValueCell } from '@molstar/core/util/value-cell';
import type { GraphicsResources } from '../context.js';
import type { CulledSegments } from '../culled-data.js';
import { TextureSpec, UniformSpec } from '../renderable/schema.js';
import type { Texture } from '../texture.js';

/**
 * GPU culling of merged render objects by the cells of their instance grids:
 * `cell-cull` tests each cell (a thread per cell) and writes the levels it is drawn at; `instance-copy` tests each
 * instance of a drawn cell (a thread per instance, of many by groups: `instance-groups.ts`) the same way and copies it at the levels of both into the
 * compacted instance buffers, a slot per level in its
 * segment's region (an atomic counter per level and segment); `cull-args` writes the instance counts into the
 * indirect records (their other words written once per layout, `merged-culler.ts`). Counters and records are
 * level-major: level `j` of segment `s` is `j * segmentCount + s`, so a level's records are one list; its region
 * starts at instance `j * instanceCount + instanceBase(s)`
 */
export const CellCullKernel = KernelCode('cell-cull', [64]);
export const InstanceCopyKernel = KernelCode('instance-copy', [64]);
export const CullArgsKernel = KernelCode('cull-args', [64]);

/** Levels the kernels handle, as the segments' level scales (two texels of 4, `tSegment`) */
export const MaxCullLevels = 8;
/** floats of a segment's row of `segmentData` (`CellCullSchema.segmentData`) */
export const CullSegmentFloats = 16;

/**
 * A depth pyramid to test occlusion against on the GPU (`HiZPass`): its levels from `minLevel` side by side in one
 * `r32f` texture (level `i` of size `2^(levelCount - 1 - i)`, at the sum of the sizes before it), the camera it was built
 * with; depth reversed (the near plane at 1)
 */
export interface OcclusionPyramid {
  readonly texture: Texture;
  readonly levelCount: number;
  readonly minLevel: number;
  /** the viewport size the levels cover */
  readonly width: number;
  readonly height: number;
  readonly view: Mat4;
  readonly projection: Mat4;
  readonly near: number;
  readonly far: number;
  /**
   * a second view drawn beside the first (stereo's right eye): the first's levels from 0 to `split` of the width, the
   * second's from `split` to 1 (`view`, `projection` the first's); a sphere occluded only where occluded in both.
   * Texels of coarse levels straddling the split hold the farther depth of both: conservative
   */
  readonly second?: OcclusionSecondView;
  /**
   * advances with each build: a pyramid served again (not built in a frame, e.g. while work is pending) is the same
   * version, of the frame it was built in
   */
  readonly version: number;
  /**
   * what is shown now, by a number (`HiZPass.setShown`: the view, the objects, the props): with another, instances the
   * levels hid may be in view (the camera moved, an object before them hidden, moved, cut), so a cull against them holds
   * no more
   */
  readonly now: number;
  /** the number as the levels were built: another where anything changed since */
  readonly of: number;
  /**
   * of what is shown now, and built after others of that, so of a frame that lacks nothing (culled against those, or
   * completed by them: a second phase's): no later ones hide more, what is culled against them holds
   * (`createCulledAgainst`)
   */
  readonly isSettled: boolean;
  /**
   * levels of the farthest back faces, seen from behind (`HiZPass.planBacks`): a texel the nearest of the backs it
   * covers, negated (so the smallest of a level's texels is the next's too); hidden is what lies wholly before them
   */
  readonly isBack?: boolean;
}

/** The second view of a pyramid (`OcclusionPyramid.second`) */
export interface OcclusionSecondView {
  readonly view: Mat4;
  readonly projection: Mat4;
  /** where its levels begin, in [0, 1] of the pyramid's width */
  readonly split: number;
}

/** Occlusion against a pyramid (`OcclusionPyramid`, `hiz_occlusion_wgsl`): its camera and layout */
export const HiZSchema = {
  uHiZ: UniformSpec('b'),
  /** the levels are of the farthest backs (`OcclusionPyramid.isBack`) */
  uHiZBack: UniformSpec('b'),
  uHiZView: UniformSpec('m4'),
  uHiZProjection: UniformSpec('m4'),
  /** the second view's (`OcclusionPyramid.second`); `uHiZSplit` 1 without it */
  uHiZSecondView: UniformSpec('m4'),
  uHiZSecondProjection: UniformSpec('m4'),
  uHiZSplit: UniformSpec('f'),
  /** near, far */
  uHiZDepthRange: UniformSpec('v2'),
  uHiZViewport: UniformSpec('v2'),
  uHiZLevelCount: UniformSpec('i'),
  uHiZMinLevel: UniformSpec('i'),
  tHiZ: TextureSpec('texture', 'r', 'float', 'nearest'),
};

type HiZValues = { [k in keyof typeof HiZSchema]: ValueCell<any> };

/** A 1×1 pyramid texture, bound while nothing is tested for occlusion */
export function createEmptyHiZ(resources: GraphicsResources): Texture {
  const texture = resources.texture('image-float32', 'r', 'float', 'nearest');
  // loaded: storage of its own (a defined texture gets it lazily)
  texture.load({ array: new Float32Array(1), width: 1, height: 1 });
  return texture;
}

/** The values of `HiZSchema` for `pyramid`; none: the test off, `empty` bound */
export function setHiZValues(values: HiZValues, pyramid: OcclusionPyramid | undefined, empty: Texture) {
  ValueCell.updateIfChanged(values.uHiZ, !!pyramid);
  if (pyramid) {
    ValueCell.updateIfChanged(values.uHiZBack, !!pyramid.isBack);
    ValueCell.update(values.uHiZView, Mat4.copy(values.uHiZView.ref.value, pyramid.view));
    ValueCell.update(values.uHiZProjection, Mat4.copy(values.uHiZProjection.ref.value, pyramid.projection));
    const { second } = pyramid;
    ValueCell.updateIfChanged(values.uHiZSplit, second ? second.split : 1);
    if (second) {
      ValueCell.update(values.uHiZSecondView, Mat4.copy(values.uHiZSecondView.ref.value, second.view));
      ValueCell.update(
        values.uHiZSecondProjection,
        Mat4.copy(values.uHiZSecondProjection.ref.value, second.projection),
      );
    }
    ValueCell.update(values.uHiZDepthRange, Vec2.set(values.uHiZDepthRange.ref.value, pyramid.near, pyramid.far));
    ValueCell.update(values.uHiZViewport, Vec2.set(values.uHiZViewport.ref.value, pyramid.width, pyramid.height));
    ValueCell.updateIfChanged(values.uHiZLevelCount, pyramid.levelCount);
    ValueCell.updateIfChanged(values.uHiZMinLevel, pyramid.minLevel);
  }
  ValueCell.updateIfChanged(values.tHiZ, pyramid?.texture ?? empty);
}

/** The cells of `HiZSchema`, the test off */
export function createHiZValues(empty: Texture): HiZValues {
  return {
    uHiZ: ValueCell.create(false),
    uHiZBack: ValueCell.create(false),
    uHiZView: ValueCell.create(Mat4()),
    uHiZProjection: ValueCell.create(Mat4()),
    uHiZSecondView: ValueCell.create(Mat4()),
    uHiZSecondProjection: ValueCell.create(Mat4()),
    uHiZSplit: ValueCell.create(1),
    uHiZDepthRange: ValueCell.create(Vec2()),
    uHiZViewport: ValueCell.create(Vec2()),
    uHiZLevelCount: ValueCell.create(0),
    uHiZMinLevel: ValueCell.create(0),
    tHiZ: ValueCell.create(empty),
  };
}

/** What the kernels test a sphere against: the frustum, the object's and the levels' distance ranges, the pyramid */
export const SphereTestSchema = {
  /** the frustum's planes (`[nx, ny, nz, constant]`) */
  uPlane0: UniformSpec('v4'),
  uPlane1: UniformSpec('v4'),
  uPlane2: UniformSpec('v4'),
  uPlane3: UniformSpec('v4'),
  uPlane4: UniformSpec('v4'),
  uPlane5: UniformSpec('v4'),
  uCameraPlane: UniformSpec('v4'),
  /** the share of the instances' distances they are spread over (`LodView.spread`) */
  uLevelSpread: UniformSpec('f'),
  /** the object's distance range (`uLod` min and max) in x and y, z > 0 where it has one */
  uLodRange: UniformSpec('v4'),
  /** per level (column) its distance range in x and y: levels 0 to 3 */
  uLevels: UniformSpec('m4'),
  /** levels 4 to 7 (`uLevels`) */
  uLevels2: UniformSpec('m4'),
  /** 0 without levels (all drawn as level 0) */
  uLevelCount: UniformSpec('i'),
  /**
   * 1 where the levels are ranges of a member's indices (a mesh's, `LodLevelsValue.ranges`): an instance is then drawn
   * at the one level whose range holds its nearest point's distance, and goes into that level's list alone; 2 where
   * their band is by each part's distance (`hasLevelBandByPart`): into every level's its extent reaches
   */
  uLevelRanges: UniformSpec('i'),
  ...HiZSchema,
  /**
   * the clip objects of an object without a clipping layer (`getCullClipCount`), in `segmentData` from vec4
   * `uClipBase` (`clip_storage_wgsl`): spheres they clip whole culled (`clipSphereClass`)
   */
  uClipObjectCount: UniformSpec('i'),
  uClipBase: UniformSpec('i'),
  /**
   * the object's transient transform (`uObjectTransform`) and its largest scale: every sphere tested (a cell's, an
   * instance's) moved by it first, as the draws move the object
   */
  uObjectTransform: UniformSpec('m4'),
  uObjectScale: UniformSpec('f'),
  /**
   * the region of the ghost of what the clip objects remove (`Renderer.renderClipGhost`), 0 for none: the cells and
   * instances in view the clip objects reach copied into it too, at one level (the coarsest), in the first phase
   */
  uGhostRegion: UniformSpec('i'),
  /**
   * per segment four vec4s (`CullSegmentFloats`): its invariant sphere (an instance's sphere by its transform: tested as
   * its cell's, drawn at the levels of both); its first slot in a region (the bits of a u32 in x), its largest sphere's
   * radius (y), its first instance (the bits of a u32 in z) and what its slots' numbers are above its instances' (in w;
   * `CulledData`); its level scales of levels 0 to 3 and 4 to 7 (`tSegment`'s, 0 where it has no triangles); after the
   * segments the clip objects (`uClipBase`), last its instances' segments (`uWorkgroupBase`)
   */
  segmentData: StorageBufferSpec('vec4<f32>', 'read'),
};

export const CellCullSchema = {
  ...SphereTestSchema,
  uCellCount: UniformSpec('i'),
  /** per cell its sphere */
  cellSpheres: StorageBufferSpec('vec4<f32>', 'read'),
  /** per cell the levels it is drawn at, a bit each (0: culled) */
  cellLevels: StorageBufferSpec('u32', 'read-write'),
};

export const InstanceCopySchema = {
  ...SphereTestSchema,
  uInstanceCount: UniformSpec('i'),
  uSegmentCount: UniformSpec('i'),
  /** the first vec4 in `segmentData` of the segments the workgroups start in (`getWorkgroupSegments`) */
  uWorkgroupBase: UniformSpec('i'),
  /**
   * the view's conversion of a member's own level starts (`CulledData`'s) into distances: x the distance per Å a pixel
   * covers (0 orthographic), y the view's pixel size, z the levels' band (as a level's draw: `uLodView`, `uLod.z`)
   */
  uLodView: UniformSpec('v4'),
  /**
   * the sphere raster (`sphere-raster.ts`): its largest radius in pixels (0: no raster regions), the pixels per Å of
   * radius over the distance (the projection's focal scale), the near plane; its regions after the levels' (`uRasterLevels`
   * of them, the levels' count)
   */
  uRasterRadius: UniformSpec('f'),
  uRasterScale: UniformSpec('f'),
  uRasterNear: UniformSpec('f'),
  /** the plane of the near test (`MergedRasterParams.plane`: the camera's own where the levels' is frozen) */
  uRasterPlane: UniformSpec('v4'),
  /** 1 orthographic: a sphere's size on screen the same at every distance (`MergedRasterParams.ortho`) */
  uRasterOrtho: UniformSpec('f'),
  uRasterLevels: UniformSpec('i'),
  /** instance clipping (`getInstanceClipCount`): the instances' centers tested against the clip objects too */
  uClipInstance: UniformSpec('i'),
  /**
   * 1 in the second phase: the instances the first left out (`uDrawnBit`), appended after its (the counters go on)
   */
  uPhase: UniformSpec('i'),
  /** the groups of the instances (`instance-groups.ts`) where it is dispatched over those listed in `groupWork`, else 0 */
  uGroupCount: UniformSpec('i'),
  groupWork: StorageBufferSpec('u32', 'read'),
  /** 1: `instanceCells` by slot (`PoseHolder.holdCells`), 0: by instance */
  uSharedCells: UniformSpec('i'),
  /** the bit of a word of `instanceCells` that tells whether the first phase drew the object's instance, written by it */
  uDrawnBit: UniformSpec('i'),
  /** per instance its cell, the bits above it (`SharedCellBits`) one an object */
  instanceCells: StorageBufferSpec('u32', 'read-write'),
  cellLevels: StorageBufferSpec('u32', 'read'),
  /** per (level, segment) the instances drawn, zeroed before */
  counters: StorageBufferSpec('atomic<u32>', 'read-write'),
  /** the regions' instance indices, written (`sCulledIndices`; its identity region written once per layout) */
  indices: StorageBufferSpec('u32', 'read-write'),
  /** the instances' data (`CulledData`), read by their slots (`segmentData`) */
  data: StorageBufferSpec('vec4<f32>', 'read'),
  /**
   * where a level's draws are not one a segment (`IsoClasses`): the first vec4 in `segmentData` of two words a level and
   * segment, the counter its instances count on and the first slot of their region; 0: one a segment
   */
  uTargetBase: UniformSpec('i'),
  /**
   * where a level's regions are smaller than their instances (`CulledRegionAnyLevel`, with `uTargetBase`): the first
   * vec4 in `segmentData` of a word a counter, the slots of its region; 0: each has room for all its instances
   */
  uCapacityBase: UniformSpec('i'),
  /**
   * the copies cut (that reach the near plane or a clip object's surface) into regions of their own too, what a solid
   * interior's caps draw: the first vec4 in `segmentData` of two words a counter, the first slot of its cut region and
   * its slots; 0: none. Their counters after the others, as many, from `uCutCounters` on
   */
  uCutBase: UniformSpec('i'),
  uCutCounters: UniformSpec('i'),
  /** the first slot of the ghost's region (`uGhostRegion`) */
  uGhostStart: UniformSpec('i'),
  /** 1: the copies at their members' far level into a region of its own after the ghost's (`getGhostLevels`) */
  uGhostFar: UniformSpec('i'),
  /** 1: `nearest` written */
  uNearest: UniformSpec('i'),
  /**
   * per segment the distance of its nearest instance drawn, of both phases, times its factor (`levelSpreadAt`), zeroed
   * before (`getNearestDistances`); read back, what a view wants of a member's levels (`MergedWants.drawn`)
   */
  nearest: StorageBufferSpec('atomic<u32>', 'read-write'),
};

/** the bits of a cell in a word shared by a list's objects, theirs from there on: eight at most (`PoseHolder.holdCells`) */
export const SharedCellBits = 24;

/** in a row of `getWorkgroupSegments`: all the workgroup's instances are of its segment */
export const WorkgroupSegmentAlone = 0x80000000;

/**
 * Per workgroup of `size` of the first `n` instances the segment of its first (`WorkgroupSegmentAlone`: of all of
 * them) and that segment's `deltas` (an instance's slot less its number, 0 without), then those of the last instance:
 * where the kernels of a thread an instance look for its segment (`instance_segment_wgsl`). Why not a segment index an
 * instance: 4 B each of millions, what the draws read by the poses' slots (`CulledData`), shared by objects of other
 * segments; four words more in a vec4
 */
export function getWorkgroupSegments(segments: CulledSegments, n: number, size: number, deltas?: Uint32Array) {
  const workgroups = Math.ceil(n / size);
  const out = new Uint32Array(Math.ceil((workgroups + 1) / 2) * 4);
  const { count, instanceBases } = segments;
  let s = 0;
  for (let w = 0; w <= workgroups; ++w) {
    const first = Math.min(w * size, n - 1);
    // the last to start there (one of no instances starts where the next does)
    while (s + 1 < count && instanceBases[s + 1] <= first) ++s;
    const isAlone = s + 1 >= count || instanceBases[s + 1] >= Math.min((w + 1) * size, n);
    out[w * 2] = isAlone ? s | WorkgroupSegmentAlone : s;
    out[w * 2 + 1] = deltas?.[s] ?? 0;
  }
  return out;
}

/**
 * The distance a word of `InstanceCopySchema.nearest` holds, Infinity where none was drawn: an f32's bits (of a distance
 * of 0 or more ordered as the distance) from the largest u32 down, so that the most is the nearest and 0 is none
 */
export function getNearestDistances(words: Uint32Array): Float32Array {
  const out = new Float32Array(words.length);
  const bits = new Uint32Array(out.buffer);
  for (let i = 0; i < words.length; ++i) bits[i] = words[i] === 0 ? 0x7f800000 : 0xffffffff - words[i];
  return out;
}

/**
 * The classes small surfaces in the vertex arena are drawn together by, the surfaces of one level and class in one draw
 * of the class's triangles (a surface's missing ones degenerate): the triangles of each. Why: a draw a surface and level
 * costs the CPU and the encoder about a microsecond, thousands of small surfaces most of a frame. The vertices are not
 * shared (no index buffer over several surfaces), what costs the GPU more the larger a class: so which are used is a
 * member's own (`LodLevelsValue.classTriangles`)
 */
export const IsoClasses = [8, 16, 32, 64, 128, 256, 512, 1024, 2048] as const;

/**
 * The classes of items drawn together (spheres, points, a tube's points: `particle-store.md` §2),
 * their sizes in items times `perItem`: items doubling from 8 (or a 2^13th of `most`, so 15 reach it) to the largest
 * member's `most`, the last that count, at most 15 (`StoreClasses`). Why up to the largest: a member's own draw at a
 * level would leave the count of draws by the members (close up, every member at the finer levels); a member's vertex
 * stage runs for its class's items, at most twice its own or the first class's (the items past its own dropped at once)
 */
export function getItemClassSizes(most: number, perItem: number): number[] {
  const n = Math.max(1, Math.ceil(most));
  let c = Math.max(8, Math.ceil(n / 2 ** 13));
  const sizes: number[] = [];
  while (c < n && sizes.length < 14) {
    sizes.push(c * perItem);
    c *= 2;
  }
  sizes.push(n * perItem);
  return sizes;
}

/**
 * Items drawn by class (`getItemClassSizes`) in objects of so many members on, a draw a member and level below. Why: a
 * copy drawn by class runs the vertex stage for its class's items, whatever the members, and what that saves is draws
 * by the members: of 100 members a cartoon close up twice the frame by class, of 850 the same, of 3,200 less. Tests
 * lower it
 */
export const AutoItemClass = { members: 500 };
/** Whether the items of an object of `type` merged of so many `members` are drawn by class where the GPU culls it */
export function hasItemClasses(type: string, members: number) {
  return (
    (type === 'spheres' || type === 'points' || type === 'cylinders' || type === 'tubes') &&
    members >= AutoItemClass.members
  );
}

/** The largest class used where a member's levels tell none (`LodLevelsValue.classTriangles`) */
export const DefaultIsoClassTriangles = 128;

/**
 * The largest class used of a member's limit `most` in an object of `members`: `auto` a larger one from thousands of
 * members on. Why: a draw saved is CPU time by the members, the vertices not shared GPU time by the copies in view,
 * whatever the members; so few members lose by it (hundreds: up to milliseconds of a frame), thousands gain
 */
export function getIsoClassTriangles(most: number | 'auto' | undefined, members: number) {
  if (most === 'auto') return members >= AutoIsoClass.members ? AutoIsoClass.triangles : DefaultIsoClassTriangles;
  return most ?? DefaultIsoClassTriangles;
}
/** `getIsoClassTriangles`' `auto`: the class used from so many members on. Tests lower the members */
export const AutoIsoClass = { members: 2000, triangles: 512 };

/** The class of a surface drawn by `count` indices (`IsoClasses`), of at most `most` triangles, -1 where drawn alone */
export function getIsoClass(count: number, most = DefaultIsoClassTriangles) {
  if (count <= 0) return -1;
  for (let c = 0; c < IsoClasses.length && IsoClasses[c] <= most; ++c) if (count <= IsoClasses[c] * 3) return c;
  return -1;
}

export const CullArgsSchema = {
  /** records: levels times segments */
  uRecordCount: UniformSpec('i'),
  /** words per record: 5 indexed (`drawIndexedIndirect`), 4 not (`drawIndirect`); the instance count is the second */
  uRecordWords: UniformSpec('i'),
  /**
   * the first record that is not of them but of a class, and the words of each: 4 of surfaces (`IsoClasses`,
   * `drawIndirect`), 5 of items (`getItemClassSizes`, `drawIndexedIndirect`)
   */
  uClassBase: UniformSpec('i'),
  uClassWords: UniformSpec('i'),
  /** 1 in the second phase: `args` holds the first's counts */
  uPhase: UniformSpec('i'),
  /** `InstanceCopySchema.uCapacityBase`: the counts past a region's room not drawn */
  uCapacityBase: UniformSpec('i'),
  /**
   * `InstanceCopySchema.uCutBase`; the cut copies' records once more all others, from word `uCutWords` on: of their
   * regions, or where one has not room for all of them of all the copies of the record they are of
   */
  uCutBase: UniformSpec('i'),
  uCutWords: UniformSpec('i'),
  segmentData: StorageBufferSpec('vec4<f32>', 'read'),
  counters: StorageBufferSpec('u32', 'read'),
  args: StorageBufferSpec('u32', 'read-write'),
  /** the second phase's records, as `args` (its other words written once per layout) */
  second: StorageBufferSpec('u32', 'read-write'),
};
