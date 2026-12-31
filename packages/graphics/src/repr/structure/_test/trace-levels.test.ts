/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import fs from 'node:fs';
import path from 'node:path';
import { describe, expect, it } from 'vitest';
import { SortedArray } from '@molstar/core/data/int';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { RuntimeContext } from '@molstar/core/task';
import { MarkerAction } from '@molstar/core/util/marker-action';
import type { ValueCell } from '@molstar/core/util/value-cell';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CIF } from '@molstar/io/reader/cif';
import { trajectoryFromMmCIF } from '@molstar/model/formats/structure/mmcif';
import { Structure, StructureElement } from '@molstar/model/model/structure';
import type { CustomProperty } from '@molstar/model/props/common/custom-property';
import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';
import { getMergedMembers, isMergedRenderObject, type GraphicsRenderObject } from '@molstar/graphics/gl/render-object';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { BuiltInColorThemes } from '@molstar/graphics/theme/color/catalog';
import { SizeTheme } from '@molstar/graphics/theme/size';
import { BuiltInSizeThemes } from '@molstar/graphics/theme/size/catalog';
import { Theme } from '@molstar/graphics/theme/theme';
import { Representation } from '../../representation.js';
import { StructureRepresentationStateBuilder } from '../representation.js';
import { CartoonRepresentationProvider } from '../representation/cartoon.js';
import { GaussianSurfaceRepresentationProvider } from '../representation/gaussian-surface.js';
import { MolecularSurfaceRepresentationProvider } from '../representation/molecular-surface.js';
import {
  DefaultPolymerTraceMeshProps,
  getPolymerTraceError,
  getPolymerTraceLevelSegments,
} from '../visual/polymer-trace-mesh.js';
import {
  getClosedPolymerTraceFrames,
  getPolymerTraceFrames,
  PolymerFrameCap,
  PolymerFrameKind,
} from '@molstar/model/props/computed/polymer-trace/frames';
import { createTubeMesh } from '@molstar/graphics/geo/geometry/tubes/tube-mesh';
import { TubeCountItems, TubeHidden, TubeProfile } from '@molstar/graphics/gl/quad-indices';
import { PolymerTraceTubeVisual, TubePiecePoints } from '../visual/polymer-trace-tube.js';
import { UnitsRepresentation } from '../units-representation.js';
import { closestOnTriangle, dot, sub, type V3 } from './closest-on-triangle.js';

// A cartoon trace's coarser levels of detail: the same trace of fewer segments after the finest in one mesh, every
// residue at every level, each within the error it is drawn by

const registries = (() => {
  const colorThemeRegistry = ColorTheme.createRegistry();
  for (const p of Object.values(BuiltInColorThemes)) colorThemeRegistry.add(p as ColorTheme.Provider<any, any, any>);
  const sizeThemeRegistry = SizeTheme.createRegistry();
  for (const p of Object.values(BuiltInSizeThemes)) sizeThemeRegistry.add(p as SizeTheme.Provider<any, any>);
  return { colorThemeRegistry, sizeThemeRegistry };
})();
const propCtx: CustomProperty.Context = {
  runtime: RuntimeContext.Synchronous,
  assetManager: new DefaultAssetManager(),
};

let crambin: Promise<Structure> | undefined;
function load1crn() {
  crambin ??= (async () => {
    const data = fs.readFileSync(path.resolve(import.meta.dirname, '../../../../../../data/examples/1crn.cif'), 'utf8');
    const parsed = await CIF.parse(data).run();
    if (parsed.isError) throw new Error(parsed.message);
    const trajectory = await trajectoryFromMmCIF(parsed.result.blocks[0], parsed.result).run();
    return Structure.ofModel(trajectory.representative);
  })();
  return crambin;
}

let p53: Promise<Structure> | undefined;
/** a chain of 393 residues (a predicted model): longer than a tube's piece and a half */
function loadP53() {
  p53 ??= (async () => {
    const file = path.resolve(import.meta.dirname, '../../../../../../data/examples/AF-P04637-F1-model_v6.bcif');
    const parsed = await CIF.parseBinary(new Uint8Array(fs.readFileSync(file))).run();
    if (parsed.isError) throw new Error(parsed.message);
    const trajectory = await trajectoryFromMmCIF(parsed.result.blocks[0], parsed.result).run();
    return Structure.ofModel(trajectory.representative);
  })();
  return p53;
}

const Segments = { quality: 'custom', linearSegments: 8, radialSegments: 16 } as const;

/** a context to draw with: levels of detail are made for one */
const graphics = {
  capabilities: { fragDepth: true },
  resources: { ownsTexture: () => true },
  isProgramSupported: () => false,
} as any;

/** A cartoon of `structure`; `tube`: its trace alone, drawn from control points (chosen with a context that draws them) */
async function createCartoon(structure: Structure, props: object, tube = false, context: any = undefined) {
  const provider = CartoonRepresentationProvider;
  await provider.ensureCustomProperties?.attach(propCtx, structure);
  const themeProps = {
    colorTheme: { name: provider.defaultColorTheme.name, params: provider.defaultColorTheme.props ?? {} },
    sizeTheme: { name: provider.defaultSizeTheme.name, params: provider.defaultSizeTheme.props ?? {} },
  };
  await Theme.ensureDependencies(propCtx, registries, { structure }, themeProps);
  // as the cartoon (the quality's props applied), its trace the control points' visual
  const repr = (
    tube
      ? Representation.createMulti(
          'Cartoon',
          { ...registries },
          provider.getParams as never,
          StructureRepresentationStateBuilder,
          {
            'polymer-trace': (ctx: never, getParams: never) =>
              UnitsRepresentation('Polymer trace', ctx, getParams, PolymerTraceTubeVisual as never),
          } as never,
        )
      : provider.factory({ ...registries, graphics: context }, provider.getParams as never)
  ) as Representation<Structure>;
  repr.setTheme(Theme.create(registries, { structure }, themeProps));
  const params = PD.getDefaultValues(provider.getParams(registries as never, structure));
  // no levels unless asked for
  const all = { ...params, ...Segments, lodTolerance: 0, ...props };
  await repr.createOrUpdate(all, structure).run();
  return { repr, props: all };
}

type TraceMesh = {
  positions: Float32Array;
  groups: Uint32Array;
  indices: Uint32Array;
  levels: LodLevelsValue;
};

/** the trace's mesh of a cartoon (its one object with triangles: crambin has no gaps and no nucleotides) */
function getTraceMesh(repr: Representation<Structure>): TraceMesh {
  const meshes: TraceMesh[] = [];
  for (const object of repr.renderObjects as ReadonlyArray<GraphicsRenderObject>) {
    const members = isMergedRenderObject(object) ? getMergedMembers(object) : [object];
    for (const member of members) {
      if (member.type !== 'mesh') continue;
      const values = member.values as GraphicsRenderObject<'mesh'>['values'];
      if (values.drawCount.ref.value === 0) continue;
      meshes.push({
        positions: values.aPosition.ref.value as Float32Array,
        groups: values.aGroup.ref.value as Uint32Array,
        indices: values.elements.ref.value as Uint32Array,
        levels: values.lodLevels.ref.value as LodLevelsValue,
      });
    }
  }
  expect(meshes.length).toBe(1);
  return meshes[0];
}

/**
 * How far the vertices of level `from` are off the surface of level `to` at most: a vertex against the triangles of its
 * residue and the ones before and after it
 */
function farthest(mesh: TraceMesh, from: number, to: number) {
  const { positions, groups, indices, levels } = mesh;
  const at = (i: number): V3 => [positions[i * 3], positions[i * 3 + 1], positions[i * 3 + 2]];
  const triangles = new Map<number, number[]>();
  const toFirst = levels[to][5] ?? 0;
  for (let t = toFirst; t < toFirst + levels[to][2]; t += 3) {
    const group = groups[indices[t]];
    let list = triangles.get(group);
    if (!list) triangles.set(group, (list = []));
    list.push(t);
  }
  const seen = new Set<number>();
  let max = 0;
  const fromFirst = levels[from][5] ?? 0;
  for (let t = fromFirst; t < fromFirst + levels[from][2]; ++t) {
    const v = indices[t];
    if (seen.has(v)) continue;
    seen.add(v);
    const p = at(v);
    let best = Infinity;
    for (let g = groups[v] - 1; g <= groups[v] + 1; ++g) {
      for (const tt of triangles.get(g) ?? []) {
        const d = sub(p, closestOnTriangle(p, at(indices[tt]), at(indices[tt + 1]), at(indices[tt + 2])));
        const squared = dot(d, d);
        // not a triangle without an area (NaN)
        if (squared < best) best = squared;
      }
    }
    expect(best).toBeLessThan(Infinity);
    max = Math.max(max, Math.sqrt(best));
  }
  return max;
}

/** the groups of level `level`'s vertices */
function levelGroups(mesh: TraceMesh, level: number) {
  const first = mesh.levels[level][5] ?? 0;
  const groups = new Set<number>();
  for (let t = first; t < first + mesh.levels[level][2]; ++t) groups.add(mesh.groups[mesh.indices[t]]);
  return groups;
}

describe("a cartoon trace's levels of detail", () => {
  it('has none without a tolerance', async () => {
    const structure = await load1crn();
    const { repr } = await createCartoon(structure, {});
    const mesh = getTraceMesh(repr);
    expect(mesh.levels.length).toBe(0);
    repr.destroy();
  });

  it('are coarser builds after the finest, every residue in each, ranged by their errors', async () => {
    const structure = await load1crn();
    const plain = await createCartoon(structure, {});
    const finestIndices = getTraceMesh(plain.repr).indices.length;
    plain.repr.destroy();

    const tolerance = 2;
    const { repr } = await createCartoon(structure, { lodTolerance: tolerance }, false, graphics);
    const mesh = getTraceMesh(repr);
    const { levels } = mesh;
    expect(levels.length).toBe(4);
    expect(levels.ranges).toBe(true);
    expect(levels.pixelSize).toBe(tolerance);

    const props = { ...DefaultPolymerTraceMeshProps, ...Segments };
    const errors = [1, 2, 3].map((level) => {
      const { linearSegments, radialSegments } = getPolymerTraceLevelSegments(props, level);
      return getPolymerTraceError(props, linearSegments, radialSegments);
    });
    expect(getPolymerTraceLevelSegments(props, 1)).toEqual({ linearSegments: 4, radialSegments: 8 });
    expect(getPolymerTraceLevelSegments(props, 3)).toEqual({ linearSegments: 1, radialSegments: 2 });

    // the finest as without levels, the others after it: each fewer triangles, from where a pixel covers its error
    // over the tolerance to where the next one's does
    expect(levels[0][2]).toBe(finestIndices);
    let first = 0;
    for (let j = 0; j < 4; ++j) {
      expect(levels[j][5]).toBe(first);
      first += levels[j][2];
      if (j > 0) expect(levels[j][2]).toBeLessThan(levels[j - 1][2] / 2);
      expect(levels[j][0]).toBeCloseTo(j === 0 ? 0 : errors[j - 1] / tolerance, 6);
      expect(levels[j][1]).toBe(j === 3 ? Infinity : levels[j + 1][0]);
    }
    expect(mesh.indices.length).toBe(first);

    // what is picked and marked: every residue has triangles at every level
    const residues = levelGroups(mesh, 0);
    expect(residues.size).toBe(46);
    for (let j = 1; j < 4; ++j) expect(levelGroups(mesh, j)).toEqual(residues);

    // within its error of the finest, both ways
    for (let j = 1; j < 4; ++j) {
      expect(farthest(mesh, 0, j), `the finest off level ${j}`).toBeLessThan(errors[j - 1]);
      expect(farthest(mesh, j, 0), `level ${j} off the finest`).toBeLessThan(errors[j - 1]);
    }
    repr.destroy();
  });

  it('are not made without a context to draw them: the finest alone, the others once there is one', async () => {
    const structure = await load1crn();
    const plain = await createCartoon(structure, {});
    const { repr } = await createCartoon(structure, { lodTolerance: 4 });
    expect(getTraceMesh(repr).levels.length).toBe(0);
    expect(getTraceMesh(repr).indices).toEqual(getTraceMesh(plain.repr).indices);
    // as a canvas attached after a load has it
    repr.setGraphics!(graphics);
    await repr.createOrUpdate().run();
    const version = repr.geometryVersion;
    expect(getTraceMesh(repr).levels.length).toBe(4);
    await repr.createOrUpdate().run();
    expect(repr.geometryVersion).toBe(version);
    plain.repr.destroy();
    repr.destroy();
  });

  it.each([GaussianSurfaceRepresentationProvider, MolecularSurfaceRepresentationProvider])(
    'of a surface are not made without a context: its quality alone (%#)',
    async (provider) => {
      const structure = await load1crn();
      const count = async (props: object) => {
        const repr = provider.factory({ ...registries }, provider.getParams as never) as Representation<Structure>;
        repr.setTheme(
          Theme.create(registries, { structure }, {
            colorTheme: { name: 'uniform', params: {} },
            sizeTheme: { name: 'uniform', params: { value: 1 } },
          } as never),
        );
        const params = PD.getDefaultValues(provider.getParams(registries as never, structure));
        await repr.createOrUpdate({ ...params, quality: 'custom', resolution: 1, ...props }, structure).run();
        const { length } = repr.renderObjects;
        const n = repr.renderObjects.reduce((s, o) => s + (o.values.drawCount.ref.value as number), 0);
        repr.destroy();
        return [length, n];
      };
      const [objects, triangles] = await count({ lodTolerance: 0 });
      expect(triangles).toBeGreaterThan(0);
      expect(await count({ lodTolerance: 4 })).toEqual([objects, triangles]);
    },
  );

  it('are made and dropped with the tolerance', async () => {
    const structure = await load1crn();
    const { repr, props } = await createCartoon(structure, {}, false, graphics);
    await repr.createOrUpdate({ ...props, lodTolerance: 1 }, structure).run();
    const mesh = getTraceMesh(repr);
    expect(mesh.levels.length).toBe(4);
    expect(mesh.levels.pixelSize).toBe(1);
    // the band before a level's start by the props, none by default: a switch
    expect(mesh.levels.fade).toBe(0);
    await repr.createOrUpdate({ ...props, lodTolerance: 1, lodFade: 0.1 }, structure).run();
    expect(getTraceMesh(repr).levels.fade).toBe(0.1);
    await repr.createOrUpdate({ ...props, lodTolerance: 0 }, structure).run();
    expect(getTraceMesh(repr).levels.length).toBe(0);
    repr.destroy();
  });
});

describe("a polymer trace's frames and its control points", () => {
  it("has a helix on its axis as a round tube, kept apart from the ribbon's frames", async () => {
    const structure = await load1crn();
    await CartoonRepresentationProvider.ensureCustomProperties?.attach(propCtx, structure);
    const unit = structure.units[0];
    const ribbon = getPolymerTraceFrames(unit, structure);
    const tube = getPolymerTraceFrames(unit, structure, true);
    expect(tube).not.toBe(ribbon);
    expect(getPolymerTraceFrames(unit, structure, true)).toBe(tube);
    expect(tube.count).toBe(ribbon.count);
    let moved = 0;
    for (let i = 0; i < ribbon.count; ++i) {
      const helix = ribbon.kinds[i] === PolymerFrameKind.Helix;
      expect(tube.kinds[i]).toBe(helix ? PolymerFrameKind.HelixTube : ribbon.kinds[i]);
      const d = Math.hypot(
        tube.positions[i * 3] - ribbon.positions[i * 3],
        tube.positions[i * 3 + 1] - ribbon.positions[i * 3 + 1],
        tube.positions[i * 3 + 2] - ribbon.positions[i * 3 + 2],
      );
      // a helix's points on its axis, about its radius off the trace atoms
      if (helix && d > 1) moved += 1;
      if (!helix) expect(d).toBeLessThan(1e-3);
    }
    expect(moved).toBeGreaterThan(10);
    // a helix goes on straight beyond its first and last point: these hold the way to the trace's point there, about a
    // residue's rise along the axis, away from the helix; no other point does
    expect(ribbon.beyond).toBeUndefined();
    let ends = 0;
    for (let i = 0; i < tube.count; ++i) {
      const b = Vec3.fromArray(Vec3(), tube.beyond!, i * 3);
      const isEnd = (tube.caps[i] & (PolymerFrameCap.start | PolymerFrameCap.end)) !== 0;
      if (tube.kinds[i] !== PolymerFrameKind.HelixTube || !isEnd) {
        expect(Vec3.magnitude(b)).toBe(0);
        continue;
      }
      ends += 1;
      expect(Vec3.magnitude(b)).toBeGreaterThan(1.2);
      expect(Vec3.magnitude(b)).toBeLessThan(1.9);
      const inside = (tube.caps[i] & PolymerFrameCap.start) !== 0 ? i + 1 : i - 1;
      const p = Vec3.fromArray(Vec3(), tube.positions, i * 3);
      const away = Vec3.sub(Vec3(), p, Vec3.fromArray(Vec3(), tube.positions, inside * 3));
      expect(Vec3.angle(b, away)).toBeLessThan(0.7);
    }
    // crambin's two helices
    expect(ends).toBe(4);
    // the ribbon's again
    expect(getPolymerTraceFrames(unit, structure).kinds).toEqual(ribbon.kinds);
  });

  it('has a frame a polymer element, by what it is of, of one sign along a chain, kept for the unit', async () => {
    const structure = await load1crn();
    await CartoonRepresentationProvider.ensureCustomProperties?.attach(propCtx, structure);
    const unit = structure.units[0];
    const frames = getPolymerTraceFrames(unit, structure);
    expect(frames.count).toBe(unit.polymerElements.length);
    expect(frames.count).toBe(46);
    expect(getPolymerTraceFrames(unit, structure)).toBe(frames);

    const kinds = new Set(frames.kinds);
    expect(kinds.has(PolymerFrameKind.Helix)).toBe(true);
    expect(kinds.has(PolymerFrameKind.Sheet)).toBe(true);
    expect(kinds.has(PolymerFrameKind.Coil)).toBe(true);
    // one chain: its ends, and up to two neighbors either way
    expect(Array.from(frames.before.subarray(0, 4))).toEqual([0, 1, 2, 2]);
    expect(Array.from(frames.after.subarray(42))).toEqual([2, 2, 1, 0]);
    const d = frames.directions;
    for (let i = 1; i < frames.count; ++i) {
      const o = i * 3;
      expect(d[o] * d[o - 3] + d[o + 1] * d[o - 2] + d[o + 2] * d[o - 1]).toBeGreaterThanOrEqual(0);
    }
  });

  it('cuts a chain where a unit lacks the residues between: the next two of each side held, no curve over them', async () => {
    const structure = await load1crn();
    await CartoonRepresentationProvider.ensureCustomProperties?.attach(propCtx, structure);
    const unit = structure.units[0];
    // residues 1 to 10 and 21 to 30 of the chain (a component of a selection)
    const { residueIndex } = unit as unknown as { residueIndex: ArrayLike<number> };
    const kept: number[] = [];
    for (let i = 0, il = unit.elements.length; i < il; ++i) {
      const r = residueIndex[unit.elements[i]];
      if (r < 10 || (r >= 20 && r < 30)) kept.push(unit.elements[i]);
    }
    const part = unit.getChild(SortedArray.ofSortedArray(kept) as unknown as StructureElement.Set);
    const partial = Structure.create([part], { parent: structure });
    const whole = getPolymerTraceFrames(unit, structure);
    expect(whole.cuts).toBe(undefined);
    const frames = getPolymerTraceFrames(part, partial);
    expect(frames.count).toBe(20);
    expect(frames.cuts!.map((c) => [c.point, c.isAfter])).toEqual([
      [9, true],
      [10, false],
      [19, true],
    ]);
    // beyond each side of the residues left out the chain's own next two, not the other side's: as in the whole chain
    const at = (f: typeof frames, i: number) => Array.from(f.positions.subarray(i * 3, i * 3 + 3));
    expect([20, 21, 22, 23].map((i) => at(frames, i))).toEqual([10, 11, 19, 18].map((i) => at(whole, i)));
    expect(Array.from(frames.after.subarray(7, 10))).toEqual([2, 2, 2]);
    expect(Array.from(frames.before.subarray(10, 13))).toEqual([2, 2, 2]);
    // of its own points alone: two chains of ten, closed there
    const closed = getClosedPolymerTraceFrames(part, partial);
    expect(closed.cuts).toBe(undefined);
    expect(closed.positions.length).toBe(20 * 3);
    expect(Array.from(closed.after.subarray(7, 10))).toEqual([2, 1, 0]);
    expect(Array.from(closed.before.subarray(10, 13))).toEqual([0, 1, 2]);
    expect(closed.caps[9] & PolymerFrameCap.end).toBe(PolymerFrameCap.end);
    expect(closed.caps[10] & PolymerFrameCap.start).toBe(PolymerFrameCap.start);
  });

  it('draws them as control points with the profile and sizes of their kind, made again for another size', async () => {
    const structure = await load1crn();
    const { repr, props } = await createCartoon(
      structure,
      {
        visuals: ['polymer-trace'],
        quality: 'custom',
        tubeLevel: 0,
      },
      true,
    );
    const frames = getPolymerTraceFrames(structure.units[0], structure);
    const read = () => {
      // the chain's own object, a member of the merged one
      const merged = repr.renderObjects.find((o) => o.type === 'tubes')!;
      const object = (isMergedRenderObject(merged) ? getMergedMembers(merged)[0] : merged) as typeof merged;
      // counted by the coarsest grid's pattern
      expect(object.values.drawCount.ref.value).toBe(46 * TubeCountItems.pattern.length);
      return object.values.tTube.ref.value.array as Float32Array;
    };
    const data = read();
    expect(data.length).toBe(46 * 12);
    const groups = new Int32Array(data.buffer, data.byteOffset, data.length);
    let arrowsBefore = 0;
    for (let i = 0; i < 46; ++i) {
      const o = i * 12;
      expect(groups[o + 3]).toBe(i);
      const kind = frames.kinds[i];
      // half the width, half the height, the profile
      const expected =
        kind === PolymerFrameKind.Helix
          ? [1, 0.2, TubeProfile.elliptical]
          : kind === PolymerFrameKind.Sheet
            ? [1, 0.2, TubeProfile.square]
            : [0.2, 0.2, TubeProfile.elliptical];
      // chain neighbors, caps and the profile in one
      const code = data[o + 9];
      expect([data[o + 7], data[o + 8], (code >> 6) & 7].map((v) => Math.round(v * 1000) / 1000)).toEqual(expected);
      expect(code & 15).toBe(frames.before[i] | (frames.after[i] << 2));
      // its place in the chain (one chain of 46): for the far level's strips, from every fourth point to four on
      expect((code >> 14) & 3).toBe(i % 4);
      expect((code >> 16) & 7).toBe(Math.min(4, 45 - i));
      // closed where the kind changes and at the chain's ends; a sheet's last an arrow, closed at both
      const arrow = (frames.caps[i] & PolymerFrameCap.arrow) !== 0;
      const changes = i === 0 || frames.kinds[i - 1] !== kind;
      if (changes) expect(code & 16).toBe(16);
      expect((code & 16) !== 0).toBe(arrow || (frames.caps[i] & PolymerFrameCap.start) !== 0);
      // and the span before an arrow: its end ring is not the arrow's wider first (no open end: a solid)
      const beforeArrow = i + 1 < 46 && frames.after[i] >= 1 && (frames.caps[i + 1] & PolymerFrameCap.arrow) !== 0;
      if (beforeArrow) arrowsBefore += 1;
      expect((code & 32) !== 0).toBe(arrow || beforeArrow || (frames.caps[i] & PolymerFrameCap.end) !== 0);
      expect(data[o + 10]).toBeCloseTo(arrow ? 1.5 : 0, 5);
      if (arrow) expect(kind).toBe(PolymerFrameKind.Sheet);
    }
    expect(arrowsBefore).toBeGreaterThan(0);

    await repr.createOrUpdate({ ...props, aspectRatio: 3, helixProfile: 'rounded' }, structure).run();
    const again = read();
    const helix = frames.kinds.indexOf(PolymerFrameKind.Helix);
    expect(again[helix * 12 + 7]).toBeCloseTo(0.6, 5);
    expect((again[helix * 12 + 9] >> 6) & 7).toBe(TubeProfile.rounded);

    // levels by the distance: four (the last the far level's strips), each all of the items, by the tolerance
    const levels = (tolerance: number) => {
      const merged = repr.renderObjects.find((o) => o.type === 'tubes')!;
      const object = (isMergedRenderObject(merged) ? getMergedMembers(merged)[0] : merged) as typeof merged;
      return object.values.lodLevels.ref.value as LodLevelsValue;
    };
    expect(levels(0).length).toBe(0);
    await repr.createOrUpdate({ ...props, lodTolerance: 2 }, structure).run();
    const two = levels(2);
    expect(two.length).toBe(4);
    expect(two.ranges).toBe(true);
    expect(two.pixelSize).toBe(2);
    for (let j = 0; j < 4; ++j) {
      expect(two[j][2]).toBe(46 * TubeCountItems.pattern.length);
      expect(two[j][0]).toBe(j === 0 ? 0 : two[j - 1][1]);
      expect(two[j][1]).toBeGreaterThan(two[j][0]);
    }
    expect(two[3][1]).toBe(Infinity);
    await repr.createOrUpdate({ ...props, lodTolerance: 4 }, structure).run();
    expect(levels(4)[1][0]).toBeCloseTo(two[1][0] / 2, 6);

    // the finest grid drawn: a custom quality's `tubeLevel`, the levels from it on
    const finest = () => {
      const merged = repr.renderObjects.find((o) => o.type === 'tubes')!;
      const object = (isMergedRenderObject(merged) ? getMergedMembers(merged)[0] : merged) as typeof merged;
      return object.values.itemLevel.ref.value;
    };
    expect(finest()).toBe(0);
    await repr.createOrUpdate({ ...props, lodTolerance: 4, tubeLevel: 3 }, structure).run();
    expect(finest()).toBe(3);
    // the two coarsest grids and the far level's strips
    expect(levels(4).length).toBe(3);
    await repr.createOrUpdate({ ...props, lodTolerance: 4, tubeLevel: 4 }, structure).run();
    expect(levels(4).length).toBe(2);
    // the strips alone: no levels
    await repr.createOrUpdate({ ...props, lodTolerance: 4, tubeLevel: 5 }, structure).run();
    expect(finest()).toBe(5);
    expect(levels(4).length).toBe(0);
    // else by the quality: finer than a built trace's segments
    await repr.createOrUpdate({ ...props, lodTolerance: 0, quality: 'medium' }, structure).run();
    expect(finest()).toBe(0);
    await repr.createOrUpdate({ ...props, lodTolerance: 0, quality: 'low' }, structure).run();
    expect(finest()).toBe(1);
    await repr.createOrUpdate({ ...props, lodTolerance: 0, quality: 'lowest' }, structure).run();
    expect(finest()).toBe(3);
  });

  it('draws a long chain as pieces: each its points and the two beyond a cut held, marked and at its level each', async () => {
    const structure = await loadP53();
    const { repr, props } = await createCartoon(
      structure,
      {
        visuals: ['polymer-trace'],
        quality: 'custom',
        tubeLevel: 1,
        lodTolerance: 2,
      },
      true,
    );
    const unit = structure.units[0];
    const frames = getPolymerTraceFrames(unit, structure);
    const n = frames.count;
    expect(n).toBeGreaterThan(1.5 * TubePiecePoints);
    expect(n).toBeLessThan(2 * TubePiecePoints);
    const merged = repr.renderObjects.find((o) => o.type === 'tubes')!;
    expect(isMergedRenderObject(merged)).toBe(true);
    const members = getMergedMembers(merged) as (typeof merged)[];
    expect(members.length).toBe(2);
    // the first piece's points and two after its cut, two before the second's and its points
    const ranges = [
      [0, TubePiecePoints, 0, TubePiecePoints + 2],
      [TubePiecePoints, n, TubePiecePoints - 2, n],
    ];
    const points: number[][] = [];
    for (let k = 0; k < 2; ++k) {
      const [first, end, from, to] = ranges[k];
      const { values } = members[k];
      expect(values.drawCount.ref.value).toBe((to - from) * TubeCountItems.pattern.length);
      const data = values.tTube.ref.value.array as Float32Array;
      const groups = new Int32Array(data.buffer, data.byteOffset, data.length);
      for (let i = from; i < to; ++i) {
        const o = (i - from) * 12;
        // a residue's group whichever piece holds it; held for its neighbors alone outside the piece's own
        expect(groups[o + 3]).toBe(i);
        expect((data[o + 9] & TubeHidden) !== 0).toBe(i < first || i >= end);
        // its neighbors along the chain, not the piece's
        expect(data[o + 9] & 15).toBe(frames.before[i] | (frames.after[i] << 2));
        if (k === 0) points[i] = Array.from(data.subarray(o, o + 3));
        else if (points[i]) expect(Array.from(data.subarray(o, o + 3))).toEqual(points[i]);
      }
      // bounds of its own, within the chain's
      const sphere = values.invariantBoundingSphere.ref.value;
      expect(sphere.radius).toBeLessThan(unit.boundary.sphere.radius + 3);
      // its levels by the distance
      expect((values.lodLevels.ref.value as LodLevelsValue).length).toBeGreaterThan(1);
    }
    const [a, b] = members.map((m) => m.values.invariantBoundingSphere.ref.value);
    expect(Vec3.distance(a.center, b.center)).toBeGreaterThan(1);

    // a selection across the cut: marked in both pieces (each holds its unit's groups)
    const marked = (k: number) => {
      const array = members[k].values.tMarker.ref.value.array as Uint8Array;
      let count = 0;
      for (let i = 0; i < n; ++i) if (array[i] !== 0) count += 1;
      return count;
    };
    expect(marked(0) + marked(1)).toBe(0);
    const residues = unit.model.atomicHierarchy.residueAtomSegments.index;
    const indices: number[] = [];
    for (let i = 0; i < unit.elements.length; ++i) {
      const r = residues[unit.elements[i]];
      if (r >= TubePiecePoints - 10 && r < TubePiecePoints + 10) indices.push(i);
    }
    const loci = StructureElement.Loci(structure, [
      { unit, indices: SortedArray.ofSortedArray<StructureElement.UnitIndex>(indices) },
    ]);
    expect(repr.mark(loci, MarkerAction.Select)).toBe(true);
    expect(marked(0)).toBe(20);
    expect(marked(1)).toBe(20);

    // made again as pieces for another size
    await repr.createOrUpdate({ ...props, sizeFactor: 0.3 }, structure).run();
    const again = repr.renderObjects.find((o) => o.type === 'tubes')!;
    expect(getMergedMembers(again).length).toBe(2);
  });

  it('takes flat and flipped faces drawn from control points too', async () => {
    const structure = await load1crn();
    const tubes = { ...graphics, isProgramSupported: () => true } as typeof graphics;
    const { repr } = await createCartoon(structure, { flatShaded: true, flipSided: true }, false, tubes);
    const [o] = repr.renderObjects;
    expect(o.type).toBe('tubes');
    const faces = () => {
      const { dFlatShaded, dFlipSided } = o.values as Record<string, ValueCell<boolean>>;
      return [dFlatShaded.ref.value, dFlipSided.ref.value];
    };
    expect(faces()).toEqual([true, true]);
    await repr.createOrUpdate({ flatShaded: false, flipSided: false }).run();
    expect(repr.renderObjects[0]).toBe(o);
    expect(faces()).toEqual([false, false]);
  });

  it('keeps its marks where another context draws it another way', async () => {
    const structure = await load1crn();
    const tubes = { ...graphics, isProgramSupported: () => true } as typeof graphics;
    const { repr } = await createCartoon(structure, {}, false, tubes);
    const residue = StructureElement.Loci(structure, [
      { unit: structure.units[0], indices: SortedArray.ofSingleton(3 as StructureElement.UnitIndex) },
    ]);
    const average = () => {
      const [o] = repr.renderObjects;
      const member = isMergedRenderObject(o) ? getMergedMembers(o)[0] : o;
      return [o.type, (member.values as { markerAverage: ValueCell<number> }).markerAverage.ref.value];
    };
    repr.mark(residue, MarkerAction.Select);
    const [kind, marked] = average();
    expect(kind).toBe('tubes');
    expect(marked).toBeGreaterThan(0);
    repr.setGraphics!(graphics);
    await repr.createOrUpdate().run();
    expect(average()).toEqual(['mesh', marked]);
    repr.mark(residue, MarkerAction.Deselect);
    repr.setGraphics!(tubes);
    await repr.createOrUpdate().run();
    expect(average()).toEqual(['tubes', 0]);
  });

  it('is the built mesh without a context that draws control points, whatever `tryUseGpu`', async () => {
    const structure = await load1crn();
    const { repr } = await createCartoon(structure, { visuals: ['polymer-trace'], tryUseGpu: true });
    expect(repr.renderObjects.some((o) => o.type === 'tubes')).toBe(false);
    expect(getTraceMesh(repr).indices.length).toBeGreaterThan(0);
  });
});

describe("a cartoon trace's bounding sphere", () => {
  const sizes = {
    default: {},
    'a size factor of 2': { sizeFactor: 2 },
    'tubular helices of a size factor of 1': { sizeFactor: 1, tubularHelices: true },
    'wide arrows': { sizeFactor: 1, aspectRatio: 10, arrowFactor: 3 },
  };

  it.each(Object.entries(sizes))('holds the tube and the built mesh, one for both: %s', async (_, props) => {
    const structure = await load1crn();
    const spheres = [true, false].map((tube) => async () => {
      const { repr } = await createCartoon(structure, { ...props, tryUseGpu: tube }, tube);
      const object = (repr.renderObjects as ReadonlyArray<GraphicsRenderObject>)
        .flatMap((o) => (isMergedRenderObject(o) ? getMergedMembers(o) : [o]))
        .find((o) => o.type === (tube ? 'tubes' : 'mesh'))!;
      const values = object.values as any;
      const positions: ArrayLike<number> = tube
        ? createTubeMesh(values.tTube.ref.value.array, structure.units[0].polymerElements.length, 0).vertices
        : values.aPosition.ref.value;
      const count = tube ? positions.length / 3 : values.uVertexCount.ref.value;
      const { center, radius } = values.invariantBoundingSphere.ref.value;
      let far = 0;
      for (let i = 0; i < count; ++i) {
        far = Math.max(
          far,
          Math.hypot(positions[3 * i] - center[0], positions[3 * i + 1] - center[1], positions[3 * i + 2] - center[2]),
        );
      }
      expect(far).toBeGreaterThan(5);
      expect(far).toBeLessThanOrEqual(radius);
      return { center: Array.from(center as ArrayLike<number>), radius };
    });
    expect(await spheres[0]()).toEqual(await spheres[1]());
  });
});
