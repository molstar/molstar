/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import fs from 'node:fs';
import path from 'node:path';
import { describe, expect, it } from 'vitest';
import { SortedArray } from '@molstar/core/data/int';
import { RuntimeContext } from '@molstar/core/task';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CIF } from '@molstar/io/reader/cif';
import { trajectoryFromMmCIF } from '@molstar/model/formats/structure/mmcif';
import { type Model, Structure, StructureElement, Unit } from '@molstar/model/model/structure';
import type { Location } from '@molstar/model/model/location';
import { ParticleSiteTrace } from '@molstar/model/model/particles/particle-list';
import { createStructureSiteTrace } from '@molstar/model/formats/particles/site-trace';
import { SecondaryStructureType } from '@molstar/model/model/structure/model/types';
import type { CustomProperty } from '@molstar/model/props/common/custom-property';
import {
  getClosedPolymerTraceFrames,
  getPolymerTraceFrames,
  PolymerFrameClosure,
  type PolymerTraceFrames,
} from '@molstar/model/props/computed/polymer-trace/frames';
import { HelixOrientationProvider } from '@molstar/model/props/computed/helix-orientation';
import { SecondaryStructureProvider } from '@molstar/model/props/computed/secondary-structure';
import { createTubeMesh } from '@molstar/graphics/geo/geometry/tubes/tube-mesh';
import { TubeLevelSegments } from '@molstar/graphics/gl/quad-indices';
import { TubeStride } from '@molstar/graphics/geo/geometry/tubes/tubes';
import type { Theme } from '@molstar/graphics/theme/theme';
import { createPolymerTraceMesh, DefaultPolymerTraceMeshProps } from '../visual/polymer-trace-mesh.js';
import { createPolymerTubeMesh, DefaultPolymerTubeMeshProps } from '../visual/polymer-tube-mesh.js';
import {
  createFramesPolymerTraceTube,
  createPolymerTraceTube,
  PolymerTraceTubeParams,
  TubePiecePoints,
} from '../visual/polymer-trace-tube.js';
import { closestOnTriangle, dot, sub, type V3 } from './closest-on-triangle.js';

// The surface drawn from a trace's control points (`createTubeMesh`, the vertex stage's copy) against the built mesh,
// residue by residue: a piece out of place is as large here as it is, not a share of an image

const propCtx: CustomProperty.Context = {
  runtime: RuntimeContext.Synchronous,
  assetManager: new DefaultAssetManager(),
};
const ctx = { runtime: RuntimeContext.Synchronous } as never;
const createTheme = (size: (location: Location) => number) =>
  ({ size: { granularity: 'group', size, props: {} } }) as unknown as Theme;
/** a residue six times as large as the next */
const SteepSizes = createTheme((l) =>
  StructureElement.Location.is(l) && Unit.isAtomic(l.unit) && l.unit.residueIndex[l.element] % 2 ? 1.2 : 0.2,
);

async function parseModel(data: string) {
  const parsed = await CIF.parse(data).run();
  if (parsed.isError) throw new Error(parsed.message);
  return (await trajectoryFromMmCIF(parsed.result.blocks[0], parsed.result).run()).representative;
}

const readExample = (name: string) =>
  fs.readFileSync(path.resolve(import.meta.dirname, '../../../../../../data/examples', name), 'utf8');

let crambin: Promise<Model> | undefined;
const load1crn = () => (crambin ??= parseModel(readExample('1crn.cif')));

/** A cyclic peptide of `n` glycines (of 1 on, without those `missing`), their backbone wound around a ring */
function createRing(n: number, missing: number[] = []) {
  const ring = (1.5 * n) / (2 * Math.PI);
  const turns = Math.round(n / 3.6);
  const at = (u: number, r: number, along = 0) => {
    const a = (2 * Math.PI * u) / n;
    const b = turns * a;
    const q = ring + r * Math.cos(b);
    return [q * Math.cos(a) - along * Math.sin(a), q * Math.sin(a) + along * Math.cos(a), r * Math.sin(b)];
  };
  const atoms: string[] = [];
  for (let i = 0; i < n; ++i) {
    if (missing.includes(i + 1)) continue;
    const add = (name: string, [x, y, z]: number[]) =>
      atoms.push(
        `${atoms.length + 1} ${name[0]} ${name} GLY A 1 ${i + 1} ${x.toFixed(3)} ${y.toFixed(3)} ${z.toFixed(3)}`,
      );
    add('N', at(i - 0.35, 1.5));
    add('CA', at(i, 2.3));
    add('C', at(i + 0.4, 1.7));
    add('O', at(i + 0.4, 1.7, 1.2));
  }
  const sequence = Array.from({ length: n }, (_, i) => `1 ${i + 1} GLY n`).join('\n');
  return parseModel(`data_ring
_entry.id ring
loop_
_entity.id
_entity.type
1 polymer
#
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
_entity_poly_seq.hetero
${sequence}
#
loop_
_chem_comp.id
_chem_comp.type
_chem_comp.name
GLY 'peptide linking' GLYCINE
#
loop_
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
${atoms.join('\n')}
`);
}

async function attach(structure: Structure, secondary?: string) {
  await SecondaryStructureProvider.attach(propCtx, structure);
  for (const model of structure.models) await HelixOrientationProvider.attach(propCtx, model);
  if (!secondary) return structure;
  const { None, Helix, Beta } = SecondaryStructureType.Flag;
  const type = Array.from(secondary, (c) => SecondaryStructureType.create(c === 'H' ? Helix : c === 'E' ? Beta : None));
  const value = SecondaryStructureProvider.get(structure).value!;
  for (const [id, of] of value) value.set(id, { ...of, type, getIndex: (i) => i });
  return structure;
}

/** crambin, a residue's secondary structure a letter (`H`elix, `E` strand, `C`oil) */
const createCrambin = async (secondary: string) => attach(Structure.ofModel(await load1crn()), secondary);

/** crambin's (or `model`'s) residues (of 1 on) that `keep` has, alone */
async function createPart(keep: (residue: number) => boolean, model?: Model, secondary?: string) {
  const structure = Structure.ofModel(model ?? (await load1crn()));
  const unit = structure.units[0] as Unit.Atomic;
  const elements = Array.from(unit.elements as ArrayLike<number>).filter((e) =>
    keep(unit.residueIndex[e as never] + 1),
  );
  const part = unit.getChild(SortedArray.ofSortedArray(elements as never));
  return attach(Structure.create([part], { parent: structure }), secondary);
}

const within = (from: number, to: number) => (residue: number) => residue >= from && residue <= to;

const getTubeProps = (props: object) =>
  ({ ...PD.getDefaultValues(PolymerTraceTubeParams), quality: 'custom', lodTolerance: 0, ...props }) as never;

function createTube(frames: PolymerTraceFrames[], props: object) {
  const tube = createFramesPolymerTraceTube(frames, 1, getTubeProps(props));
  return { data: tube.pointData.ref.value.array as Float32Array, count: tube.pointCount };
}

interface Surface {
  positions: ArrayLike<number>;
  groups: ArrayLike<number>;
  indices: ArrayLike<number>;
  vertexCount: number;
  triangleCount: number;
  /** its bounding sphere, where it is a visual's */
  sphere?: { center: ArrayLike<number>; radius: number };
}

const getVertex = ({ positions }: Surface, i: number): V3 => [
  positions[i * 3],
  positions[i * 3 + 1],
  positions[i * 3 + 2],
];

/**
 * Per group how far the farthest of its vertices of `a` is from the surface of `b`, of it or beside it (`isCyclic`: the
 * last beside the first); every fifth vertex: some of every ring. NaN where one is none
 */
function getApart(a: Surface, b: Surface, groupCount: number, isCyclic: boolean) {
  const triangles: { corners: [V3, V3, V3]; middle: V3; radius: number }[][] = Array.from(
    { length: groupCount },
    () => [],
  );
  for (let t = 0; t < b.triangleCount; ++t) {
    const corners = [0, 1, 2].map((k) => getVertex(b, b.indices[t * 3 + k])) as [V3, V3, V3];
    const middle = [0, 1, 2].map((k) => (corners[0][k] + corners[1][k] + corners[2][k]) / 3) as V3;
    const radius = Math.max(...corners.map((c) => Math.hypot(...sub(c, middle))));
    triangles[b.groups[b.indices[t * 3]]].push({ corners, middle, radius });
  }
  const apart = new Array<number>(groupCount).fill(0);
  for (let i = 0; i < a.vertexCount; i += 5) {
    const g = a.groups[i];
    const p = getVertex(a, i);
    if (!p.every(Number.isFinite)) apart[g] = NaN;
    let nearest = Infinity;
    for (const h of [g, g - 1, g + 1]) {
      for (const { corners, middle, radius } of triangles[isCyclic ? (h + groupCount) % groupCount : h] ?? []) {
        // not nearer than what is found already
        const reach = nearest + radius;
        const [x, y, z] = [p[0] - middle[0], p[1] - middle[1], p[2] - middle[2]];
        if (x * x + y * y + z * z > reach * reach) continue;
        const d = sub(p, closestOnTriangle(p, ...corners));
        // (not a triangle without an area: NaN)
        const distance = Math.sqrt(dot(d, d));
        if (distance < nearest) nearest = distance;
      }
    }
    apart[g] = Math.max(apart[g], nearest);
  }
  return apart;
}

/** The groups (of 1 on) with an edge of one triangle alone: a surface not closed there */
function getOpenResidues(surface: Surface) {
  const { indices, groups, triangleCount } = surface;
  // the same vertex within 5e-4, whatever side of a step of the grid it is on
  const keys = new Map<string, number>();
  const findKey = (i: number) => {
    const p = getVertex(surface, i);
    for (let k = 0; k < 8; ++k) {
      const found = keys.get(p.map((x, d) => Math.round(x * 1000 + ((k >> d) & 1 ? 0.25 : -0.25))).join());
      if (found !== undefined) return found;
    }
    keys.set(p.map((x) => Math.round(x * 1000)).join(), keys.size);
    return keys.size - 1;
  };
  // of each vertex once: some six triangles share it
  const found = new Map<number, number>();
  const keyOf = (i: number) => {
    let key = found.get(i);
    if (key === undefined) found.set(i, (key = findKey(i)));
    return key;
  };
  const edges = new Map<string, { count: number; group: number }>();
  for (let t = 0; t < triangleCount; ++t) {
    const corners = [0, 1, 2].map((k) => indices[t * 3 + k]);
    const own = corners.map(keyOf);
    if (new Set(own).size < 3) continue;
    for (let k = 0; k < 3; ++k) {
      const ends = [own[k], own[(k + 1) % 3]].sort((x, y) => x - y).join();
      const edge = edges.get(ends);
      if (edge) edge.count += 1;
      else edges.set(ends, { count: 1, group: groups[corners[k]] });
    }
  }
  const open = new Set<number>();
  for (const { count, group } of edges.values()) if (count === 1) open.add(group + 1);
  return Array.from(open).sort((x, y) => x - y);
}

type TraceProps = { tubularHelices?: boolean; roundCap?: boolean };

/** The two surfaces of `structure`'s first unit, of the segments of the tube's grid `level` */
function createSurfaces(structure: Structure, props: TraceProps, theme = createTheme(() => 1), level = 1) {
  const unit = structure.units[0];
  const mesh = createPolymerTraceMesh(ctx, unit, structure, theme, {
    ...DefaultPolymerTraceMeshProps,
    linearSegments: TubeLevelSegments[level][0],
    radialSegments: TubeLevelSegments[level][1],
    ...props,
  });
  const built: Surface = {
    positions: mesh.vertexBuffer.ref.value,
    groups: mesh.groupBuffer.ref.value,
    indices: mesh.indexBuffer.ref.value,
    vertexCount: mesh.vertexCount,
    triangleCount: mesh.triangleCount,
    sphere: mesh.boundingSphere,
  };
  const { pointData, pointCount, boundingSphere } = createPolymerTraceTube(
    ctx,
    unit,
    structure,
    theme,
    getTubeProps(props),
  );
  const drawn = createTubeMesh(pointData.ref.value.array as Float32Array, pointCount, level);
  return { built, tube: { ...drawn, positions: drawn.vertices, sphere: boundingSphere } as Surface };
}

/** The residues where the two are farther apart than `bound` (Angstrom), either from the other */
function getFarResidues(structure: Structure, props: TraceProps, bound: number, theme?: Theme) {
  const { built, tube } = createSurfaces(structure, props, theme);
  const { count, before } = getPolymerTraceFrames(structure.units[0], structure, props.tubularHelices);
  const isCyclic = before.includes(PolymerFrameClosure);
  const toTube = getApart(built, tube, count, isCyclic);
  const toMesh = getApart(tube, built, count, isCyclic);
  const far: string[] = [];
  for (let i = 0; i < count; ++i) {
    if (!(toTube[i] < bound && toMesh[i] < bound))
      far.push(`${i + 1}: ${toTube[i].toFixed(2)} ${toMesh[i].toFixed(2)}`);
  }
  return far;
}

const Traces = {
  // from a helix and to one, coil and strand on either side
  sides: 'CCCCCCHHHHHHHHHHHHHEEEEECCCEEEEEHHHHHHHHHHCCCC',
  // a coil's one residue last, and between two helices
  'a last coil': 'CCEEEEEHHHHHHHHHCCCHHHHHHHHHHHHHCCHHHHHHHHHHHC',
  'a last strand': 'CCCCCEEEHHHHHHHHCCCHHHHHHHHHHHHHCHHHHHHHHHHHHE',
  // helices of a residue, at the chain's ends too, of two and three
  'short helices': 'HCCCCCCHHHHHHHHHCCCEEEEHEEEECCCHCHCCCHHCHHHCCH',
  // strands whose direction is near a right angle to the curve, next to an axis
  'a strand turned': 'EEEEHCCCCCCCEEEEHHHHCCECCHHHHHHEEHCEHHHHCCCCCC',
};
/** `n` letters in runs of one to six, another for each `seed` */
function createRuns(letters: string, n: number, seed: number) {
  let state = seed * 7919 + 13;
  const pick = (count: number) => {
    state = (state * 1664525 + 1013904223) >>> 0;
    return Math.floor((state / 2 ** 32) * count);
  };
  let runs = '';
  while (runs.length < n) runs += letters[pick(letters.length)].repeat(1 + pick(6));
  return runs.slice(0, n);
}

const Ribbons = { tubularHelices: false };
const Tubular = { tubularHelices: true };
const RoundCaps = { tubularHelices: true, roundCap: true };

describe("a polymer's trace from its control points against the built mesh", () => {
  it('is where the mesh is along tubular helices, their ends and what is next to them', {
    tags: ['medium'],
  }, async () => {
    for (const [name, secondary] of Object.entries(Traces)) {
      const structure = await createCrambin(secondary);
      for (const props of [Tubular, RoundCaps]) {
        // (vertices are 0.2 to 0.3 apart; a helix of one residue between two round caps 0.42)
        expect(getFarResidues(structure, props, 0.45), `${name}, ${JSON.stringify(props)}`).toEqual([]);
      }
    }
  });

  it('is where the mesh is whatever comes after what', { tags: ['medium'] }, async () => {
    for (let seed = 0; seed < 6; ++seed) {
      const secondary = createRuns('HEC', 46, seed);
      const structure = await createCrambin(secondary);
      for (const props of [Ribbons, RoundCaps])
        expect(getFarResidues(structure, props, 0.45), `${secondary}, ${JSON.stringify(props)}`).toEqual([]);
    }
  });

  it('goes on halfway to the residue left out wherever a unit cuts its chain, open there, as the mesh', {
    tags: ['medium'],
  }, async () => {
    const model = await load1crn();
    for (let seed = 0; seed < 12; ++seed) {
      const secondary = createRuns('HEC', 46, seed);
      const kept = createRuns('x-', 46, seed + 100);
      const structure = await createPart((i) => kept[i - 1] === 'x', model, secondary);
      const residues = Array.from(kept, (c, i) => (c === 'x' ? i + 1 : 0)).filter((i) => i);
      // where the kind changes there is a cap, and at both ends of a strand's arrow
      const isArrow = (i: number) => secondary[i - 1] === 'E' && secondary[i] !== 'E';
      const isOpen = (i: number, next: number) =>
        !isArrow(i) && next >= 1 && next <= 46 && kept[next - 1] !== 'x' && secondary[i - 1] === secondary[next - 1];
      const open = residues.flatMap((r, i) => (isOpen(r, r - 1) || isOpen(r, r + 1) ? [i + 1] : []));
      for (const props of [Ribbons, RoundCaps]) {
        const message = `${secondary}, ${kept}, ${JSON.stringify(props)}`;
        expect(getFarResidues(structure, props, 0.45), message).toEqual([]);
        expect(getOpenResidues(createSurfaces(structure, props).tube), message).toEqual(open);
      }
      // kept apart from the structure: its own points alone, closed at the last
      const { data, count } = createTube([getClosedPolymerTraceFrames(structure.units[0], structure)], {});
      const alone = createTubeMesh(data, count, 1);
      expect(count, kept).toBe(residues.length);
      expect(getOpenResidues({ ...alone, positions: alone.vertices }), `${secondary}, ${kept}, closed`).toEqual([]);
    }
  });

  it.each(['1crn.cif', '1bna_confal_pyramids.cif'])(
    'is within its bounding sphere in any part of a chain: %s',
    { tags: ['medium'] },
    async (name) => {
      const whole = await attach(Structure.ofModel(await parseModel(readExample(name))));
      const unit = whole.units[0] as Unit.Atomic;
      const trace = Array.from(unit.polymerElements as ArrayLike<number>);
      const residues = trace.map((e) => unit.residueIndex[e as never]);
      const parts: [number, number][] = [[0, trace.length - 1]];
      for (let i = 0; i < trace.length; ++i) {
        for (const n of [1, 3]) if (i + n <= trace.length) parts.push([i, i + n - 1]);
      }
      const out: string[] = [];
      for (const [first, last] of parts) {
        const within = (e: number) =>
          unit.residueIndex[e as never] >= residues[first] && unit.residueIndex[e as never] <= residues[last];
        const all = Array.from(unit.elements as ArrayLike<number>).filter(within);
        // of all atoms, and of the trace's alone: no side chains around it
        for (const elements of [all, trace.filter(within)]) {
          const part = unit.getChild(SortedArray.ofSortedArray(elements as never));
          const structure = Structure.create([part], { parent: whole });
          await attach(structure);
          for (const props of [Ribbons, Tubular, { sizeFactor: 1 }, { ...RoundCaps, sizeFactor: 1 }]) {
            const theme = 'sizeFactor' in props ? SteepSizes : createTheme(() => 1);
            const { tube, built } = createSurfaces(structure, props, theme, 0);
            // one for both
            expect(tube.sphere!.radius).toBeCloseTo(built.sphere!.radius, 4);
            const putty = createPolymerTubeMesh(ctx, part, structure, theme, {
              ...DefaultPolymerTubeMeshProps,
              ...props,
            });
            const around = { positions: putty.vertexBuffer.ref.value, vertexCount: putty.vertexCount } as Surface;
            for (const [kind, surface, { center, radius }] of [
              ['tube', tube, tube.sphere!],
              ['mesh', built, built.sphere!],
              ['putty', around, putty.boundingSphere],
            ] as const) {
              let far = 0;
              for (let i = 0; i < surface.vertexCount; ++i)
                far = Math.max(
                  far,
                  Math.hypot(...sub(getVertex(surface, i), Array.from(center as ArrayLike<number>) as V3)),
                );
              if (!(far <= radius + 1e-3))
                out.push(
                  `${kind} ${first + 1}-${last + 1} ${elements.length} ${JSON.stringify(props)}: ${far - radius}`,
                );
            }
          }
        }
      }
      expect(out).toEqual([]);
    },
  );

  it('is the trace of the whole chain where a unit has a part of it', async () => {
    for (const secondary of [Traces.sides, Traces['short helices']]) {
      const whole = await createCrambin(secondary);
      for (const props of [Ribbons, RoundCaps]) {
        const all = createSurfaces(whole, props).tube;
        for (const [from, to] of [
          [1, 9],
          [10, 21],
          [22, 46],
          [15, 15],
        ]) {
          const structure = await createPart(within(from, to), undefined, secondary);
          const { tube } = createSurfaces(structure, props);
          const groups = Array.from(tube.groups, (g) => g + from - 1);
          // as many vertices, of a round helix from another angle around on (it has no direction across of its own)
          expect(tube.vertexCount).toBe(Array.from(all.groups).filter((g) => within(from, to)(g + 1)).length);
          const apart = Math.max(...getApart({ ...tube, groups }, all, 46, false));
          expect(apart, `${secondary}, ${from} to ${to}, ${JSON.stringify(props)}`).toBeLessThan(0.03);
        }
      }
    }
  });

  it('is where the mesh is along ribbons, turned to the same side where a helix starts and ends', async () => {
    for (const name of ['sides', 'short helices'] as const)
      expect(getFarResidues(await createCrambin(Traces[name]), Ribbons, 0.45), name).toEqual([]);
  });

  it("goes on to the neighbor's size up to a cap, as within a helix or strand", async () => {
    for (const props of [Ribbons, Tubular, RoundCaps]) {
      for (const name of ['sides', 'short helices'] as const) {
        // (as above, of sizes up to 1.2)
        const far = getFarResidues(await createCrambin(Traces[name]), props, 0.54, SteepSizes);
        expect(far, `${name}, ${JSON.stringify(props)}`).toEqual([]);
      }
    }
  });

  it('goes on through residues without the atoms of their direction', async () => {
    // the CA atoms alone of residues within the first helix, and to its end
    for (const [from, to] of [
      [12, 13],
      [18, 19],
    ]) {
      const lines = readExample('1crn.cif').split(/\r?\n/);
      const kept = lines.filter((line) => {
        const f = line.split(/\s+/);
        return f[0] !== 'ATOM' || f[3] === 'CA' || +f[8] < from || +f[8] > to;
      });
      const structure = await attach(Structure.ofModel(await parseModel(kept.join('\n'))), Traces.sides);
      const frames = getPolymerTraceFrames(structure.units[0], structure);
      // one helix, not cut where the atoms end
      expect(Array.from(frames.caps.subarray(6, 19))).toEqual([1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2]);
      for (const props of [Ribbons, Tubular])
        expect(getFarResidues(structure, props, 0.45), `${from} to ${to}, ${JSON.stringify(props)}`).toEqual([]);
    }
  });

  it('ends where the mesh does for a chain of coarse elements, and where some are left out', async () => {
    const all = Structure.ofModel(await parseModel(readExample('ihm-coarse-8zzh.cif')));
    const unit = all.units.find((u) => !Unit.isAtomic(u))!;
    const elements = Array.from(unit.elements as ArrayLike<number>).slice(0, 40);
    const kept = {
      all: () => true,
      'without four': (_: number, i: number) => i < 20 || i >= 24,
      'one apart': (_: number, i: number) => i < 20 || i === 24,
    };
    for (const [name, keep] of Object.entries(kept)) {
      const part = unit.getChild(SortedArray.ofSortedArray(elements.filter(keep) as never));
      const structure = await attach(Structure.create([part]));
      expect(getFarResidues(structure, Ribbons, 0.45), name).toEqual([]);
      for (const surface of Object.values(createSurfaces(structure, Ribbons)))
        expect(getOpenResidues(surface), name).toEqual([]);
    }
  });

  it('closes a cyclic polymer, whatever is across', { tags: ['medium'] }, async () => {
    const n = 36;
    const model = await createRing(n);
    expect(model.atomicRanges.cyclicPolymerMap.size).toBe(2);
    const across = {
      helix: 'H'.repeat(8) + 'C'.repeat(20) + 'H'.repeat(8),
      coil: 'CCCC' + 'H'.repeat(28) + 'CCCC',
      strand: 'EEEEE' + 'C'.repeat(26) + 'EEEEE',
      'a strand to a coil': 'C'.repeat(31) + 'EEEEE',
      'a coil to a helix': 'H'.repeat(8) + 'C'.repeat(28),
      'a helix all around': 'H'.repeat(n),
    };
    for (const [name, secondary] of Object.entries(across)) {
      const structure = await attach(Structure.ofModel(model), secondary);
      for (const props of [Ribbons, Tubular, RoundCaps])
        expect(getFarResidues(structure, props, 0.45), `${name}, ${JSON.stringify(props)}`).toEqual([]);
    }
  });

  it('ends a cyclic polymer where residues beside its closure are missing, and closes it as far as they go', {
    tags: ['medium'],
  }, async () => {
    const n = 14;
    const across = { helix: 'H'.repeat(n), strand: 'EEEEE' + 'CCCC' + 'EEEEE', coil: 'C'.repeat(n) };
    for (const missing of [2, 3, n - 2, n - 1]) {
      const model = await createRing(n, [missing]);
      expect(model.atomicRanges.cyclicPolymerMap.size).toBe(2);
      for (const [name, all] of Object.entries(across)) {
        const structure = await attach(Structure.ofModel(model), all.slice(0, missing - 1) + all.slice(missing));
        for (const props of [Ribbons, Tubular, RoundCaps]) {
          const message = `without ${missing}, ${name}, ${JSON.stringify(props)}`;
          expect(getFarResidues(structure, props, 0.45), message).toEqual([]);
          const { built, tube } = createSurfaces(structure, props);
          expect(getOpenResidues(tube), message).toEqual([]);
          // (the mesh is open where a strand's arrow starts, wider than the ribbon before it)
          if (name !== 'strand') expect(getOpenResidues(built), message).toEqual([]);
        }
      }
    }
  });

  it('is capped at the end of a cyclic polymer whose other end the unit lacks', { tags: ['medium'] }, async () => {
    const model = await createRing(36);
    // (both open where a unit cuts a chain within)
    for (const [from, to, cut] of [
      [1, 30, 30],
      [5, 36, 1],
    ]) {
      const structure = await createPart(within(from, to), model);
      for (const props of [Ribbons, Tubular, RoundCaps]) {
        const { built, tube } = createSurfaces(structure, props);
        expect(getOpenResidues(built), `${from} to ${to}, ${JSON.stringify(props)}`).toEqual([cut]);
        expect(getOpenResidues(tube), `${from} to ${to}, ${JSON.stringify(props)}`).toEqual([cut]);
        expect(getFarResidues(structure, props, 0.45), `${from} to ${to}, ${JSON.stringify(props)}`).toEqual([]);
      }
      const { vertexBuffer, groupBuffer, indexBuffer, vertexCount, triangleCount } = createPolymerTubeMesh(
        ctx,
        structure.units[0],
        structure,
        createTheme(() => 1),
        DefaultPolymerTubeMeshProps,
      );
      const putty = {
        positions: vertexBuffer.ref.value,
        groups: groupBuffer.ref.value,
        indices: indexBuffer.ref.value,
        vertexCount,
        triangleCount,
      };
      expect(getOpenResidues(putty), `putty, ${from} to ${to}`).toEqual([cut]);
    }
  });

  it('is whole for cyclic polymers of two and three residues', async () => {
    for (const n of [2, 3]) {
      const model = await createRing(n);
      for (const kind of ['H', 'E', 'C']) {
        const structure = await attach(Structure.ofModel(model), kind.repeat(n));
        for (const props of [Ribbons, Tubular]) {
          for (const [name, surface] of Object.entries(createSurfaces(structure, props))) {
            const message = `${n} ${kind}, ${JSON.stringify(props)}, ${name}`;
            // (of two residues a helix's axis and a strand's trace have both at one place: a tube of no length, nothing
            // of it drawn)
            const isPoint = name === 'tube' && n === 2 && (kind === 'E' || (kind === 'H' && props === Tubular));
            if (isPoint) expect(surface.triangleCount, message).toBe(0);
            else expect(surface.triangleCount, message).toBeGreaterThan(0);
            expect(
              Array.from(surface.positions)
                .slice(0, surface.vertexCount * 3)
                .every(Number.isFinite),
              message,
            ).toBe(true);
          }
        }
      }
    }
  });

  it('closes a cyclic polymer in a particle target and in pieces, and not where a unit lacks its other end', async () => {
    const structure = await attach(Structure.ofModel(await createRing(36)), 'H'.repeat(36));
    const [unit] = structure.units;
    const frames = getPolymerTraceFrames(unit, structure);
    expect([frames.before[0], frames.after[35]]).toEqual([PolymerFrameClosure, PolymerFrameClosure]);
    const own = createTube([frames], {});
    const alone = createTubeMesh(own.data, own.count, 1);
    // after another, its groups its points' among all
    const both = createTube([frames, frames], {});
    const all = createTubeMesh(both.data, both.count, 1);
    expect(all.vertices.slice(alone.vertices.length)).toEqual(alone.vertices);
    expect(all.groups.slice(alone.groups.length)).toEqual(alone.groups.map((g) => g + 36));
    // stored with sites and read again
    const trace = await createStructureSiteTrace(RuntimeContext.Synchronous, structure);
    const origin = [0, 0, 0] as never;
    const stored = ParticleSiteTrace.unpack(ParticleSiteTrace.pack(trace, origin, 0.001), origin, 0.001);
    expect(createTube([{ ...stored, kinds: ParticleSiteTrace.getShapes(stored) }], {}).count).toBe(own.count);

    const part = await createPart(within(1, 30), structure.model);
    const cut = getPolymerTraceFrames(part.units[0], part);
    expect([cut.before[0], cut.after[29], cut.caps[0] & 1, cut.cuts?.length]).toEqual([2, 2, 1, 2]);
    const open = getClosedPolymerTraceFrames(part.units[0], part);
    expect([open.before[0], open.after[29], open.caps[0] & 1, open.cuts]).toEqual([0, 0, 1, undefined]);

    const long = await attach(Structure.ofModel(await createRing(400)));
    const theme = createTheme(() => 1);
    const surface = (piece?: number) => {
      const tube = createPolymerTraceTube(
        ctx,
        long.units[0],
        long,
        theme,
        getTubeProps({}),
        undefined,
        undefined,
        piece,
      );
      return createTubeMesh(tube.pointData.ref.value.array as Float32Array, tube.pointCount, 3).vertices;
    };
    const pieces = Array.from({ length: Math.ceil(404 / TubePiecePoints) }, (_, i) => surface(i));
    expect(Float32Array.from(pieces.flatMap((p) => Array.from(p)))).toEqual(surface());
  });

  it('is whole and in place for a part of a chain that cuts a helix to a residue, reading none of what is beside it', async () => {
    // crambin's helices: 7 to 19 and 23 to 30
    const parts = await Promise.all(
      [
        [1, 7],
        [19, 46],
        [19, 20],
        [6, 7],
        [30, 46],
        [10, 14],
      ].map(([from, to]) => createPart(within(from, to))),
    );
    const frames = parts.map((s) => getPolymerTraceFrames(s.units[0], s, true));
    for (const roundCap of [false, true]) {
      const props = { tubularHelices: true, roundCap };
      const { data, count } = createTube(frames, props);
      const all = createTubeMesh(data, count, 1);
      let offset = 0;
      for (const f of frames) {
        const own = createTube([f], props);
        const alone = createTubeMesh(own.data, own.count, 1);
        expect(alone.vertices.every(Number.isFinite) && alone.normals.every(Number.isFinite)).toBe(true);
        // no farther from its point than a residue's span and a helix's radius
        for (let i = 0; i < alone.vertexCount; ++i) {
          const o = alone.points[i] * TubeStride;
          const d = Math.hypot(...[0, 1, 2].map((k) => alone.vertices[i * 3 + k] - own.data[o + k]));
          expect(d).toBeLessThan(4);
        }
        // beside others in one tube the same
        const at = all.points.indexOf(offset + alone.points[0]) * 3;
        expect(all.vertices.slice(at, at + alone.vertices.length)).toEqual(alone.vertices);
        offset += own.count;
      }
    }
  });
});
