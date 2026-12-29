/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { GridPositions } from '@molstar/core/math/geometry/grid-positions';
import { Frustum3D } from '@molstar/core/math/geometry/primitives/frustum3d';
import { Plane3D } from '@molstar/core/math/geometry/primitives/plane3d';
import { Mat4, Quat, Vec3 } from '@molstar/core/math/linear-algebra';
import type { StorageBuffer } from '@molstar/graphics/gl/compute';
import { type createPagedCuller, PagedPoseWords } from '@molstar/graphics/gl/compute/paged-cull';
import { LevelSpread } from '@molstar/graphics/gl/renderable';
import {
  PageRecordWords,
  type ParticlePageStore,
  StorePageBits,
  StorePageSize,
  type StoreBlock,
} from '@molstar/graphics/repr/particles/representation/target/page-store';
import { CustomProperties } from '@molstar/model/model/custom-property';
import type { ParticleList } from '@molstar/model/model/particles/particle-list';

import { ValueCell } from '@molstar/core/util/value-cell';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ColorNames } from '@molstar/core/util/color/names';
import { Spheres } from '@molstar/graphics/geo/geometry/spheres/spheres';
import { createDataArray } from '@molstar/graphics/gl/renderable/util';
import { createMergedValues } from '@molstar/graphics/gl/renderable/merged';
import { type MergeableValues } from '@molstar/graphics/gl/renderable/merged';

// A page store's lists and views for tests of its cull (`paged-cull.ts`), and what the cull drew read back.

/** two snorm16 of a word (`pack2x16snorm`) */
export function unpackSnorm(word: number): [number, number] {
  const lo = (word << 16) >> 16;
  const hi = word >> 16;
  return [Math.max(-1, lo / 32767), Math.max(-1, hi / 32767)];
}

/**
 * the regions' pose slots and the poses they read: per region its slots written (from its first, its count's within
 * its room; the raster regions', from `rasterBase`, below their first)
 */
export async function readRegions(
  culler: ReturnType<typeof createPagedCuller>,
  counts: StorageBuffer,
  rasterBase = Infinity,
) {
  const regionCount = culler.regionCount;
  const c = new Uint32Array(await counts.readAsync(0, regionCount * 4));
  // the phase's layout, as laid out again in the frame where it was: the second's slots after the first's counts
  const second = counts === culler.secondCounts;
  const words = new Uint32Array(await culler.bases.readAsync(0, regionCount * 20));
  const firstsBase = second ? culler.firstsBase : 0;
  const roomsBase = second ? culler.roomsBase : regionCount * 2;
  const past = words.map((_, r) => (second && r < regionCount ? words[regionCount + r] : 0));
  const bases = words.map((_, r) => (r < regionCount ? words[firstsBase + r] + (r >= rasterBase ? 0 : past[r]) : 0));
  const rooms = words.map((_, r) =>
    r < regionCount ? words[roomsBase + r] - Math.min(words[roomsBase + r], past[r]) : 0,
  );
  const indices = new Uint32Array(await culler.indices.readAsync(0, culler.indexRoom * 4));
  const poses = new Uint32Array(await culler.poses.readAsync(0, culler.poses.byteLength));
  const regions: number[][] = [];
  let total = 0;
  for (let region = 0; region < regionCount; ++region) {
    const n = Math.min(c[region], rooms[region]);
    const slots: number[] = [];
    const from = region >= rasterBase ? bases[region] - past[region] - n : bases[region];
    // cut at the indices' room, as the draws' arguments (none written past it)
    const to = Math.min(from + n, culler.indexRoom);
    for (let k = from; k < to; ++k) slots.push(indices[k]);
    regions.push(slots);
    total += slots.length;
  }
  return { regions, poses, total, counts: c };
}

/**
 * `block`'s instances in the regions read (`readRegions`; `front`: the words before the poses): their count, and the
 * largest difference of a pose from the one composed on the CPU (`ParticlePageStore.compose`)
 */
export function compareComposed(
  store: ParticlePageStore,
  block: StoreBlock,
  { regions, poses }: { readonly regions: readonly number[][]; readonly poses: Uint32Array },
  front = 0,
) {
  const composed = store.compose(block);
  const at = new Map<number, number>();
  composed.slots.forEach((slot, i) => at.set(slot, i));
  const floats = new Float32Array(poses.buffer);
  let count = 0;
  let largest = 0;
  for (const region of regions) {
    for (const k of region) {
      const o = front + k * PagedPoseWords;
      // a copy's instance none of the block's
      if (poses[o + 7] >>> 16) continue;
      const index = poses[o + 6];
      const slot = store.records[(index >> StorePageBits) * PageRecordWords + 7] + (index & (StorePageSize - 1));
      const i = at.get(slot);
      if (i === undefined) continue;
      count += 1;
      const pose = [...floats.subarray(o, o + 4), ...unpackSnorm(poses[o + 4]), ...unpackSnorm(poses[o + 5])];
      for (let a = 0; a < 8; ++a) largest = Math.max(largest, Math.abs(pose[a] - composed.poses[i * 8 + a]));
    }
  }
  return { count, largest };
}

/** `n` particles in a 100 Å box (a deterministic scatter), targets by `targetOf`, rotated, radii a particle */
export function createList(n: number, targetOf: (i: number) => number, grid: boolean): ParticleList {
  const coordinates = new Float32Array(n * 3);
  const rotations = new Float32Array(n * 4);
  const q = Quat();
  for (let i = 0; i < n; ++i) {
    coordinates.set([(i * 37) % 100, (i * 61) % 97, (i * 13) % 89], i * 3);
    Quat.setAxisAngle(q, Vec3.normalize(Vec3(), Vec3.create(1, i % 3, 2)), i * 0.3);
    rotations.set([q[0], q[1], q[2], q[3]], i * 4);
  }
  return {
    count: n,
    targets: Int32Array.from({ length: n }, (_, i) => targetOf(i)),
    targetInfo: new Map(),
    coordinates: grid ? GridPositions.fromFloat(coordinates) : coordinates,
    rotations: grid ? Int16Array.from(rotations, (x) => Math.round(x * 32767)) : rotations,
    radii: Float32Array.from({ length: n }, (_, i) => 1 + (i % 5) * 0.5),
    getParticleLabel: (i) => `${i}`,
    sourceData: { kind: 'test', name: 'test', data: {} },
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
  };
}

/**
 * a camera at `eye` looking at `target`, a narrow frustum (`t`, its half width at its near plane 1 away; its far plane
 * `far` away): its planes, its camera plane, two levels by distance
 */
export function createView(eye: Vec3, target: Vec3, t = 0.08, far = 400) {
  const view = Mat4.lookAt(Mat4(), eye, target, Vec3.create(0, 1, 0));
  const proj = Mat4.perspective(Mat4(), -t, t, t, -t, 1, far);
  const frustum = Frustum3D.fromProjectionMatrix(Frustum3D(), Mat4.mul(Mat4(), proj, view));
  const dir = Vec3.normalize(Vec3(), Vec3.sub(Vec3(), target, eye));
  const cameraPlane = Plane3D.create(dir, -Vec3.dot(dir, eye));
  const split = Vec3.distance(eye, target);
  const levels = Mat4.zero();
  levels[0] = 0;
  levels[1] = split;
  levels[4] = split;
  levels[5] = 1e9;
  return { frustum, cameraPlane, levels, levelCount: 2, spread: LevelSpread };
}

/** a page store's changes of none */
export const noChanges = () => ({
  written: [],
  released: [],
  copies: [],
  members: new Set<number>(),
  freed: [],
  grown: false,
});

/**
 * the merged values of `store` as a target representation's pool: its members (targets 1 and 3) and the gaps' member,
 * the store's changes taken (`setChanges` the next)
 */
export function createPagedMerged(store: ParticlePageStore) {
  const members: MergeableValues[] = [];
  for (let i = 0; i < 3; ++i) {
    const values = Spheres.Utils.createValuesSimple(
      Spheres.createEmpty(),
      PD.getDefaultValues(Spheres.Params),
      ColorNames.orange,
      1,
    ) as unknown as MergeableValues;
    ValueCell.update(values.colorType, 'instance');
    ValueCell.update(values.markerType, 'instance');
    members.push(values);
  }
  const markers = ValueCell.create(createDataArray(store.pageCapacity * StorePageSize, 1, Uint8Array));
  let pending: ReturnType<ParticlePageStore['takeChanges']> = store.takeChanges();
  const merged = createMergedValues('spheres', members[0], members, true, false, {
    layers: new Map([
      ['tColor', ValueCell.create(createDataArray(store.pageCapacity * StorePageSize, 4, Uint8Array))],
      ['tMarker', markers],
    ]),
    paged: {
      source: store,
      takeChanges: () => {
        const taken = pending;
        pending = noChanges();
        return taken;
      },
      reaches: [2, 3, 1.5],
    },
  });
  return { merged, members, markers, setChanges: (c: typeof pending) => (pending = c) };
}
