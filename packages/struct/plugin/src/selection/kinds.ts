/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// An adapter per kind past structures (plugin › Selection › A selection of any kind): a volume's, a shape's and a
// particle list's part made from a `NodePart` at a level, added, subtracted, toggled and extended, counted in words,
// remapped on a rebuild. A chunk of its own, loaded at the first part of these kinds (`selection/model.ts`
// `loadKinds`): a session that selects only atoms never loads it.

import { HalfOpenRanges } from '@molstar/core/data/int/half-open-ranges';
import { Interval } from '@molstar/core/data/int/interval';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { SortedArray } from '@molstar/core/data/int/sorted-array';
import { codedError } from '../reporting/errors.js';
import { Loci } from '@molstar/model/model/loci';
import { Particle, type ParticleList } from '@molstar/model/model/particles/particle-list';
import { Shape, ShapeGroup } from '@molstar/model/model/shape';
import { Volume } from '@molstar/model/model/volume/volume';
import type { NodeSelected } from './model.js';
import type { IndexRanges, NodeKind, NodeLevel, NodePart } from './types.js';

/**
 * Indices per instance (an instance's copy of a volume or a shape; a list's particles at instance 0), as half-open
 * ranges: a whole volume less a few cells is a few ranges, never a cells-sized array (`@molstar/core`'s
 * `HalfOpenRanges`).
 */
type Sets = Map<number, HalfOpenRanges>;

/** A part in words: its count and what it counts ("14 volume cells", "1 shape"). */
export interface PartCount {
  readonly count: number;
  readonly words: string;
}

export interface KindAdapter {
  readonly kind: NodeKind;
  /** The part a `NodePart` names in `data`, at `level`; none: the node's data is not of this kind. */
  fromInput(part: NodePart, data: unknown, level: NodeLevel): Loci | undefined;
  union(a: Loci, b: Loci): Loci;
  subtract(a: Loci, b: Loci): Loci;
  /** Every index of `b` within `a`. */
  contains(a: Loci, b: Loci): boolean;
  isEmpty(l: Loci): boolean;
  count(l: Loci): PartCount;
  /** Shift+click: from the last pick to `to`, every index between them in one instance; else `to` alone. */
  span(from: Loci, to: Loci): Loci;
  /** The node's whole part (Select all, Invert). */
  whole(data: unknown): Loci;
  /** The part on the node's data after a rebuild (the same grid, groups, particles where they are there), else none. */
  remap(l: Loci, data: unknown): Loci | undefined;
}

const EngineLevel: Record<NodeLevel, Loci.KindGranularity> = {
  cell: 'cell',
  segment: 'segment',
  'whole-volume': 'volume',
  group: 'group',
  instance: 'instance',
  'whole-shape': 'shape',
  particle: 'particle',
  'whole-list': 'particleList',
};

const plural = (n: number, one: string, many = `${one}s`) => `${n} ${n === 1 ? one : many}`;

/**
 * A part's ranges, each index checked within `[0, size)` (`struct.selection.bad-part` past it): never expanded, so a
 * range of a billion is refused, not allocated.
 */
function rangesOf(ranges: IndexRanges, size: number, what: string): HalfOpenRanges {
  const pairs: number[] = [];
  for (const r of ranges) {
    const [lo, hi] = typeof r === 'number' ? [r, r] : r;
    if (!Number.isInteger(lo) || !Number.isInteger(hi) || lo < 0 || hi < lo || hi >= size) {
      throw codedError(
        'struct.selection.bad-part',
        `${what} ${typeof r === 'number' ? r : `${lo}–${hi}`} is past the ${size} there are`,
      );
    }
    pairs.push(lo, hi + 1);
  }
  return HalfOpenRanges.normalize(pairs);
}

/** An ordered set as ranges: an interval one range, a sorted array its runs. */
function rangesOfSet(set: OrderedSet<number>): HalfOpenRanges {
  if (Interval.is(set)) {
    return Interval.size(set) ? Int32Array.of(Interval.start(set), Interval.end(set)) : HalfOpenRanges.Empty;
  }
  const pairs: number[] = [];
  OrderedSet.forEach(set, (v) => {
    const last = pairs.length - 1;
    if (last > 0 && pairs[last] === v) pairs[last] = v + 1;
    else pairs.push(v, v + 1);
  });
  return Int32Array.from(pairs);
}

/** Ranges as the engine's ordered sets: each run of two or more an interval, the single indices one sorted array. */
function setsOfRanges(r: HalfOpenRanges): OrderedSet<number>[] {
  const out: OrderedSet<number>[] = [];
  const singles: number[] = [];
  for (let k = 0; k < r.length; k += 2) {
    if (r[k + 1] - r[k] === 1) singles.push(r[k]);
    else out.push(Interval.ofBounds(r[k], r[k + 1]) as OrderedSet<number>);
  }
  if (singles.length) out.push(OrderedSet.ofSortedArray(SortedArray.ofSortedArray(singles)));
  return out;
}

const range = (n: number): HalfOpenRanges => (n > 0 ? Int32Array.of(0, n) : HalfOpenRanges.Empty);

function add(sets: Sets, i: number, r: HalfOpenRanges) {
  const cur = sets.get(i);
  sets.set(i, cur ? HalfOpenRanges.union(cur, r) : r);
}

function unionSets(a: Sets, b: Sets): Sets {
  const out = new Map(a);
  for (const [i, r] of b) add(out, i, r);
  return out;
}

function subtractSets(a: Sets, b: Sets): Sets {
  const out = new Map(a);
  for (const [i, r] of b) {
    const cur = out.get(i);
    if (!cur) continue;
    const next = HalfOpenRanges.subtract(cur, r);
    if (next.length) out.set(i, next);
    else out.delete(i);
  }
  return out;
}

function containsSets(a: Sets, b: Sets): boolean {
  for (const [i, r] of b) {
    if (!r.length) continue;
    const cur = a.get(i);
    if (!cur || HalfOpenRanges.subtract(r, cur).length) return false;
  }
  return true;
}

function sizeOf(sets: Sets): number {
  let n = 0;
  for (const r of sets.values()) n += HalfOpenRanges.size(r);
  return n;
}

/** Every instance holds all `n` indices. */
function isAll(sets: Sets, instances: number, n: number): boolean {
  if (sets.size !== instances) return false;
  for (const r of sets.values()) if (r.length !== 2 || r[0] !== 0 || r[1] !== n) return false;
  return true;
}

function spanSets(from: Sets, to: Sets): Sets {
  if (from.size !== 1 || to.size !== 1) return to;
  const [[fi, fr]] = [...from];
  const [[ti, tr]] = [...to];
  if (fi !== ti || !fr.length || !tr.length) return to;
  const lo = Math.min(fr[0], tr[0]);
  const hi = Math.max(fr[fr.length - 1], tr[tr.length - 1]);
  return new Map([[ti, Int32Array.of(lo, hi)]]);
}

// --- a volume ------------------------------------------------------------------------------------------------------

/** The instances of a part (none: every one), checked within the data's. */
function instancesOf(part: NodePart, count: number): number[] {
  if (!part.instances) return Array.from({ length: count }, (_, i) => i);
  const r = rangesOf(part.instances, count, 'Instance');
  const out: number[] = [];
  for (let k = 0; k < r.length; k += 2) for (let i = r[k]; i < r[k + 1]; i++) out.push(i);
  return out;
}

/** A volume part's sets in `unit` (whole and an isosurface: every cell of every instance). */
function volumeSets(l: Loci, unit: 'cell' | 'segment'): Sets {
  const out: Sets = new Map();
  if (Volume.Cell.isLoci(l) && unit === 'cell') {
    for (const e of l.elements) {
      const r = rangesOfSet(e.indices);
      OrderedSet.forEach(e.instances, (i) => add(out, i, r));
    }
  } else if (Volume.Segment.isLoci(l) && unit === 'segment') {
    for (const e of l.elements) {
      const r = rangesOfSet(e.segments);
      OrderedSet.forEach(e.instances, (i) => add(out, i, r));
    }
  } else if (Volume.Segment.isLoci(l)) {
    // segments as cells: the runs of cells whose value's set holds one of them (no cells-sized array)
    const seg = Volume.Segmentation.get(l.volume);
    const data = l.volume.grid.cells.data;
    for (const e of l.elements) {
      const want = new Set(OrderedSet.toArray(e.segments));
      const pairs: number[] = [];
      if (seg) {
        for (let c = 0; c < data.length; c++) {
          const set = seg.sets.get(data[c]);
          if (!set) continue;
          let hit = false;
          for (const x of set) if (want.has(x)) hit = true;
          if (!hit) continue;
          const last = pairs.length - 1;
          if (last > 0 && pairs[last] === c) pairs[last] = c + 1;
          else pairs.push(c, c + 1);
        }
      }
      const r = Int32Array.from(pairs);
      OrderedSet.forEach(e.instances, (i) => add(out, i, r));
    }
  } else if (Volume.isLoci(l) || Volume.Isosurface.isLoci(l) || Volume.Cell.isLoci(l)) {
    const all = range(l.volume.grid.cells.data.length);
    if (Volume.Cell.isLoci(l)) for (const e of l.elements) OrderedSet.forEach(e.instances, (i) => out.set(i, all));
    else OrderedSet.forEach(l.instances, (i) => out.set(i, all));
  }
  return out;
}

function volumeOf(l: Loci): Volume {
  return (l as { volume: Volume }).volume;
}

function volumeLoci(volume: Volume, sets: Sets, unit: 'cell' | 'segment'): Loci {
  const instances = volume.instances.length;
  if (unit === 'cell' && isAll(sets, instances, volume.grid.cells.data.length))
    return Volume.Loci(volume, Interval.ofLength(instances as Volume.InstanceIndex));
  const order = [...sets.keys()].sort((a, b) => a - b);
  const one = (i: number) => OrderedSet.ofSingleton(i as Volume.InstanceIndex);
  // an element per run of an instance: the engine marks each as an interval
  return unit === 'cell'
    ? Volume.Cell.Loci(
        volume,
        order.flatMap((i) =>
          setsOfRanges(sets.get(i)!).map((s) => ({ indices: s as OrderedSet<Volume.CellIndex>, instances: one(i) })),
        ),
      )
    : Volume.Segment.Loci(
        volume,
        order.flatMap((i) =>
          setsOfRanges(sets.get(i)!).map((s) => ({
            segments: s as OrderedSet<Volume.SegmentIndex>,
            instances: one(i),
          })),
        ),
      );
}

/** The unit two volume parts meet in: segments when both are, else cells. */
const volumeUnit = (a: Loci, b: Loci): 'cell' | 'segment' =>
  Volume.Segment.isLoci(a) && Volume.Segment.isLoci(b) ? 'segment' : 'cell';

/** A segmentation's segment count bound (its largest index, plus one); none without a segmentation. */
function segmentBound(v: Volume): number {
  const seg = Volume.Segmentation.get(v);
  let max = -1;
  if (seg) for (const k of seg.segments.keys()) max = Math.max(max, k);
  return max + 1;
}

const VolumeAdapter: KindAdapter = {
  kind: 'volume',
  fromInput(part, data, level) {
    if (!Volume.is(data)) return undefined;
    const v = data as Volume;
    const sets: Sets = new Map();
    const instances = instancesOf(part, v.instances.length);
    let unit: 'cell' | 'segment' = 'cell';
    let r: HalfOpenRanges | undefined;
    if (part.cells) r = rangesOf(part.cells, v.grid.cells.data.length, 'Cell');
    else if (part.segments) {
      unit = 'segment';
      r = rangesOf(part.segments, segmentBound(v), 'Segment');
    }
    if (!r) {
      const l = Volume.Loci(v, ofIndices(instances) as OrderedSet<Volume.InstanceIndex>);
      return Loci.applyGranularity(l, EngineLevel[level]);
    }
    for (const i of instances) sets.set(i, r);
    return Loci.applyGranularity(volumeLoci(v, sets, unit), EngineLevel[level]);
  },
  union: (a, b) => {
    const u = volumeUnit(a, b);
    return volumeLoci(volumeOf(a), unionSets(volumeSets(a, u), volumeSets(b, u)), u);
  },
  subtract: (a, b) => {
    const u = volumeUnit(a, b);
    return volumeLoci(volumeOf(a), subtractSets(volumeSets(a, u), volumeSets(b, u)), u);
  },
  contains: (a, b) => {
    const u = volumeUnit(a, b);
    return containsSets(volumeSets(a, u), volumeSets(b, u));
  },
  isEmpty: (l) => Loci.isEmpty(l),
  count(l) {
    if (Volume.isLoci(l) || Volume.Isosurface.isLoci(l)) return { count: 1, words: '1 volume' };
    if (Volume.Segment.isLoci(l)) {
      const n = sizeOf(volumeSets(l, 'segment'));
      return { count: n, words: plural(n, 'volume segment') };
    }
    const n = sizeOf(volumeSets(l, 'cell'));
    return { count: n, words: plural(n, 'volume cell') };
  },
  span(from, to) {
    const u = volumeUnit(from, to);
    return volumeLoci(volumeOf(to), spanSets(volumeSets(from, u), volumeSets(to, u)), u);
  },
  whole: (data) => {
    const v = data as Volume;
    return Volume.Loci(v, Interval.ofLength(v.instances.length as Volume.InstanceIndex));
  },
  remap(l, data) {
    if (!Volume.is(data)) return undefined;
    const v = data as Volume;
    const was = volumeOf(l);
    if (was === v) return l;
    // the same values only (a decorator's copy, a representation rebuilt): the engine's cell array itself; a volume read
    // again, of the same size or not, has cells that mean something else, so its part goes as with a removed node
    if (was.grid.cells.data !== v.grid.cells.data) return undefined;
    const n = v.instances.length;
    const keep = (s: Sets): Sets => new Map([...s].filter(([i]) => i < n));
    const u = Volume.Segment.isLoci(l) ? 'segment' : 'cell';
    const sets = keep(volumeSets(l, u));
    return sets.size ? volumeLoci(v, sets, u) : undefined;
  },
};

// --- a shape -------------------------------------------------------------------------------------------------------

function shapeSets(l: Loci): Sets {
  const out: Sets = new Map();
  if (ShapeGroup.isLoci(l)) for (const g of l.groups) add(out, g.instance, rangesOfSet(g.ids));
  else if (Shape.isLoci(l)) {
    const all = range(l.shape.groupCount);
    for (let i = 0; i < l.shape.transforms.length; i++) out.set(i, all);
  }
  return out;
}

function shapeLoci(shape: Shape, sets: Sets): Loci {
  if (isAll(sets, shape.transforms.length, shape.groupCount)) return Shape.Loci(shape);
  const order = [...sets.keys()].sort((a, b) => a - b);
  return ShapeGroup.Loci(
    shape,
    order.flatMap((instance) => setsOfRanges(sets.get(instance)!).map((ids) => ({ ids, instance }))),
  );
}

const shapeOf = (l: Loci) => (l as { shape: Shape }).shape;
const isShape = (x: unknown): x is Shape =>
  !!x && typeof (x as Shape).groupCount === 'number' && Array.isArray((x as Shape).transforms);

const ShapeAdapter: KindAdapter = {
  kind: 'shape',
  fromInput(part, data, level) {
    if (!isShape(data)) return undefined;
    if (!part.groups) return Loci.applyGranularity(Shape.Loci(data), EngineLevel[level]);
    const r = rangesOf(part.groups, data.groupCount, 'Group');
    const sets: Sets = new Map(instancesOf(part, data.transforms.length).map((i) => [i, r]));
    return Loci.applyGranularity(shapeLoci(data, sets), EngineLevel[level]);
  },
  union: (a, b) => shapeLoci(shapeOf(a), unionSets(shapeSets(a), shapeSets(b))),
  subtract: (a, b) => shapeLoci(shapeOf(a), subtractSets(shapeSets(a), shapeSets(b))),
  contains: (a, b) => containsSets(shapeSets(a), shapeSets(b)),
  isEmpty: (l) => Loci.isEmpty(l),
  count(l) {
    if (Shape.isLoci(l)) return { count: 1, words: '1 shape' };
    const n = sizeOf(shapeSets(l));
    return { count: n, words: plural(n, 'shape group') };
  },
  span: (from, to) => shapeLoci(shapeOf(to), spanSets(shapeSets(from), shapeSets(to))),
  whole: (data) => Shape.Loci(data as Shape),
  remap(l, data) {
    if (!isShape(data)) return undefined;
    const was = shapeOf(l);
    if (was === data) return l;
    // the same source and groups only (a representation's params changed): a shape made from other data, or with other
    // groups, numbers its groups anew, so its part goes as with a removed node
    if (was.sourceData !== data.sourceData || was.groupCount !== data.groupCount) return undefined;
    const sets: Sets = new Map();
    for (const [i, r] of shapeSets(l)) if (i < data.transforms.length) sets.set(i, r);
    return sets.size ? shapeLoci(data, sets) : undefined;
  },
};

// --- a particle list -----------------------------------------------------------------------------------------------

const particlesOf = (l: Loci) => (l as Particle.Loci).particles;
const listSets = (l: Loci): Sets => new Map([[0, rangesOfSet((l as Particle.Loci).indices)]]);
/** A list's part as the engine's one ordered set (a particle loci holds one): an interval when it is one run. */
function listLoci(list: ParticleList, sets: Sets): Loci {
  const r = sets.get(0) ?? HalfOpenRanges.Empty;
  if (r.length === 2) return Particle.Loci(list, Interval.ofBounds(r[0], r[1]) as OrderedSet<number>);
  const out: number[] = [];
  for (let k = 0; k < r.length; k += 2) for (let i = r[k]; i < r[k + 1]; i++) out.push(i);
  return Particle.Loci(list, ofIndices(out));
}

const ParticlesAdapter: KindAdapter = {
  kind: 'particles',
  fromInput(part, data, level) {
    if (!Particle.is(data)) return undefined;
    const list = data as ParticleList;
    const r = part.particles ? rangesOf(part.particles, list.count, 'Particle') : range(list.count);
    return Loci.applyGranularity(listLoci(list, new Map([[0, r]])), EngineLevel[level]);
  },
  union: (a, b) => listLoci(particlesOf(a), unionSets(listSets(a), listSets(b))),
  subtract: (a, b) => listLoci(particlesOf(a), subtractSets(listSets(a), listSets(b))),
  contains: (a, b) => containsSets(listSets(a), listSets(b)),
  isEmpty: (l) => Loci.isEmpty(l),
  count(l) {
    const list = particlesOf(l);
    const n = Particle.lociSize(l as Particle.Loci);
    if (OrderedSet.size((l as Particle.Loci).indices) === list.count && list.count > 1)
      return { count: n, words: '1 particle list' };
    return { count: n, words: plural(n, 'particle') };
  },
  span: (from, to) => listLoci(particlesOf(to), spanSets(listSets(from), listSets(to))),
  whole: (data) => listLoci(data as ParticleList, new Map([[0, range((data as ParticleList).count)]])),
  remap(l, data) {
    if (!Particle.is(data)) return undefined;
    const next = Particle.remapLoci(l as Particle.Loci, data as ParticleList);
    return Loci.isEmpty(next) ? undefined : next;
  },
};

function ofIndices(xs: readonly number[]): OrderedSet<number> {
  return OrderedSet.ofSortedArray(SortedArray.ofSortedArray(xs));
}

export const KindAdapters: Readonly<Record<NodeKind, KindAdapter>> = {
  volume: VolumeAdapter,
  shape: ShapeAdapter,
  particles: ParticlesAdapter,
};

/** Each node's part by `f` from its whole (Select all, Invert), dropping the empty ones; `data` reads a node's data. */
export function nodesBy<R>(
  nodes: ReadonlyMap<R, NodeSelected>,
  data: (ref: R, kind: NodeKind) => unknown,
  f: (whole: Loci, n: NodeSelected, k: KindAdapter) => Loci,
): Map<R, NodeSelected> {
  const out = new Map<R, NodeSelected>();
  for (const [ref, n] of nodes) {
    const d = data(ref, n.kind);
    if (d === undefined) continue;
    const k = KindAdapters[n.kind];
    const loci = f(k.whole(d), n, k);
    if (k.isEmpty(loci)) continue;
    const c = k.count(loci);
    out.set(ref, { kind: n.kind, loci, count: c.count, words: c.words });
  }
  return out;
}
