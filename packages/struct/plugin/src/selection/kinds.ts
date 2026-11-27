/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// An adapter per kind past structures (plugin › Selection › A selection of any kind): a volume's, a shape's and a
// particle list's part made from a `NodePart` at a level, added, subtracted, toggled and extended, counted in words,
// remapped on a rebuild. A chunk of its own, loaded at the first part of these kinds (`selection/model.ts`
// `loadKinds`): a session that selects only atoms never loads it.

import { Interval } from '@molstar/core/data/int/interval';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { SortedArray } from '@molstar/core/data/int/sorted-array';
import { Loci } from '@molstar/model/model/loci';
import { Particle, type ParticleList } from '@molstar/model/model/particles/particle-list';
import { Shape, ShapeGroup } from '@molstar/model/model/shape';
import { Volume } from '@molstar/model/model/volume/volume';
import type { IndexRanges, NodeKind, NodeLevel, NodePart } from './types.js';

/** Indices per instance (an instance's copy of a volume or a shape; a list's particles at instance 0). */
type Sets = Map<number, OrderedSet<number>>;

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

/** Ranges as indices, ascending, each once. */
function fromRanges(ranges: IndexRanges): number[] {
  const out: number[] = [];
  for (const r of ranges) {
    if (typeof r === 'number') out.push(r);
    else for (let i = r[0]; i <= r[1]; i++) out.push(i);
  }
  return [...new Set(out)].sort((a, b) => a - b);
}

const plural = (n: number, one: string, many = `${one}s`) => `${n} ${n === 1 ? one : many}`;

function ofIndices(xs: readonly number[]): OrderedSet<number> {
  return OrderedSet.ofSortedArray(SortedArray.ofSortedArray(xs));
}

function unionSets(a: Sets, b: Sets): Sets {
  const out = new Map(a);
  for (const [i, s] of b) {
    const cur = out.get(i);
    out.set(i, cur ? OrderedSet.union(cur, s) : s);
  }
  return out;
}

function subtractSets(a: Sets, b: Sets): Sets {
  const out = new Map(a);
  for (const [i, s] of b) {
    const cur = out.get(i);
    if (!cur) continue;
    const next = OrderedSet.subtract(cur, s);
    if (OrderedSet.size(next)) out.set(i, next);
    else out.delete(i);
  }
  return out;
}

function containsSets(a: Sets, b: Sets): boolean {
  for (const [i, s] of b) {
    if (OrderedSet.size(s) === 0) continue;
    const cur = a.get(i);
    if (!cur || !OrderedSet.isSubset(cur, s)) return false;
  }
  return true;
}

function sizeOf(sets: Sets): number {
  let n = 0;
  for (const s of sets.values()) n += OrderedSet.size(s);
  return n;
}

/** Every instance holds all `n` indices. */
function isAll(sets: Sets, instances: number, n: number): boolean {
  if (sets.size !== instances) return false;
  for (const s of sets.values()) if (OrderedSet.size(s) !== n) return false;
  return true;
}

function spanSets(from: Sets, to: Sets): Sets {
  if (from.size !== 1 || to.size !== 1) return to;
  const [[fi, fs]] = [...from];
  const [[ti, ts]] = [...to];
  if (fi !== ti || !OrderedSet.size(fs) || !OrderedSet.size(ts)) return to;
  const lo = Math.min(OrderedSet.min(fs), OrderedSet.min(ts));
  const hi = Math.max(OrderedSet.max(fs), OrderedSet.max(ts));
  return new Map([[ti, Interval.ofRange(lo, hi) as OrderedSet<number>]]);
}

// --- a volume ------------------------------------------------------------------------------------------------------

const allOf = (n: number) => Interval.ofLength(n) as OrderedSet<number>;

/** A volume part's sets in `unit` (whole and an isosurface: every cell of every instance). */
function volumeSets(l: Loci, unit: 'cell' | 'segment'): Sets {
  const out: Sets = new Map();
  if (Volume.Cell.isLoci(l) && unit === 'cell') {
    for (const e of l.elements) for (const i of OrderedSet.toArray(e.instances)) add(out, i, e.indices);
  } else if (Volume.Segment.isLoci(l) && unit === 'segment') {
    for (const e of l.elements) for (const i of OrderedSet.toArray(e.instances)) add(out, i, e.segments);
  } else if (Volume.Segment.isLoci(l)) {
    // segments as cells: the cells whose value's set holds one of them
    const seg = Volume.Segmentation.get(l.volume);
    const data = l.volume.grid.cells.data;
    for (const e of l.elements) {
      const want = new Set(OrderedSet.toArray(e.segments));
      const cells: number[] = [];
      if (seg) {
        for (let c = 0; c < data.length; c++) {
          const set = seg.sets.get(data[c]);
          if (!set) continue;
          for (const s of set) {
            if (want.has(s)) {
              cells.push(c);
              break;
            }
          }
        }
      }
      for (const i of OrderedSet.toArray(e.instances)) add(out, i, ofIndices(cells));
    }
  } else if (Volume.isLoci(l) || Volume.Isosurface.isLoci(l) || Volume.Cell.isLoci(l)) {
    const n = l.volume.grid.cells.data.length;
    const instances = Volume.Cell.isLoci(l)
      ? l.elements.flatMap((e) => OrderedSet.toArray(e.instances))
      : OrderedSet.toArray(l.instances);
    for (const i of instances) out.set(i, allOf(n));
  }
  return out;
}

function add(sets: Sets, i: number, s: OrderedSet<number>) {
  const cur = sets.get(i);
  sets.set(i, cur ? OrderedSet.union(cur, s) : s);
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
  return unit === 'cell'
    ? Volume.Cell.Loci(
        volume,
        order.map((i) => ({ indices: sets.get(i)! as OrderedSet<Volume.CellIndex>, instances: one(i) })),
      )
    : Volume.Segment.Loci(
        volume,
        order.map((i) => ({ segments: sets.get(i)! as OrderedSet<Volume.SegmentIndex>, instances: one(i) })),
      );
}

/** The unit two volume parts meet in: segments when both are, else cells. */
const volumeUnit = (a: Loci, b: Loci): 'cell' | 'segment' =>
  Volume.Segment.isLoci(a) && Volume.Segment.isLoci(b) ? 'segment' : 'cell';

const VolumeAdapter: KindAdapter = {
  kind: 'volume',
  fromInput(part, data, level) {
    if (!Volume.is(data)) return undefined;
    const v = data as Volume;
    const instances = ofIndices(
      part.instances ? fromRanges(part.instances) : v.instances.map((_, i) => i),
    ) as OrderedSet<Volume.InstanceIndex>;
    let l: Loci;
    if (part.cells) l = Volume.Cell.Loci(v, [{ indices: ofIndices(fromRanges(part.cells)) as never, instances }]);
    else if (part.segments)
      l = Volume.Segment.Loci(v, [{ segments: ofIndices(fromRanges(part.segments)) as never, instances }]);
    else l = Volume.Loci(v, instances);
    return Loci.applyGranularity(l, EngineLevel[level]);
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
  if (ShapeGroup.isLoci(l)) for (const g of l.groups) add(out, g.instance, g.ids);
  else if (Shape.isLoci(l)) {
    const all = allOf(l.shape.groupCount);
    for (let i = 0; i < l.shape.transforms.length; i++) out.set(i, all);
  }
  return out;
}

function shapeLoci(shape: Shape, sets: Sets): Loci {
  if (isAll(sets, shape.transforms.length, shape.groupCount)) return Shape.Loci(shape);
  const order = [...sets.keys()].sort((a, b) => a - b);
  return ShapeGroup.Loci(
    shape,
    order.map((instance) => ({ ids: sets.get(instance)!, instance })),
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
    const ids = ofIndices(fromRanges(part.groups));
    const instances = part.instances ? fromRanges(part.instances) : data.transforms.map((_, i) => i);
    const l = ShapeGroup.Loci(
      data,
      instances.map((instance) => ({ ids, instance })),
    );
    return Loci.applyGranularity(l, EngineLevel[level]);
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
    for (const [i, s] of shapeSets(l)) if (i < data.transforms.length) sets.set(i, s);
    return sets.size ? shapeLoci(data, sets) : undefined;
  },
};

// --- a particle list -----------------------------------------------------------------------------------------------

const particlesOf = (l: Loci) => (l as Particle.Loci).particles;
const listSets = (l: Loci): Sets => new Map([[0, (l as Particle.Loci).indices]]);
const listLoci = (list: ParticleList, sets: Sets): Loci => Particle.Loci(list, sets.get(0) ?? OrderedSet.Empty);

const ParticlesAdapter: KindAdapter = {
  kind: 'particles',
  fromInput(part, data, level) {
    if (!Particle.is(data)) return undefined;
    const list = data as ParticleList;
    const l = Particle.Loci(list, part.particles ? ofIndices(fromRanges(part.particles)) : allOf(list.count));
    return Loci.applyGranularity(l, EngineLevel[level]);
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
  whole: (data) => Particle.Loci(data as ParticleList, allOf((data as ParticleList).count)),
  remap(l, data) {
    if (!Particle.is(data)) return undefined;
    const next = Particle.remapLoci(l as Particle.Loci, data as ParticleList);
    return Loci.isEmpty(next) ? undefined : next;
  },
};

export const KindAdapters: Readonly<Record<NodeKind, KindAdapter>> = {
  volume: VolumeAdapter,
  shape: ShapeAdapter,
  particles: ParticlesAdapter,
};
