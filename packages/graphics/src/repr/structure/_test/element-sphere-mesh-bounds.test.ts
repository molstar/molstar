/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author 0G-Bhqc <3472741086@qq.com>
 */

import fs from 'node:fs';
import path from 'node:path';
import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CIF } from '@molstar/io/reader/cif';
import { trajectoryFromMmCIF } from '@molstar/model/formats/structure/mmcif';
import { Structure } from '@molstar/model/model/structure';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { BuiltInColorThemes } from '@molstar/graphics/theme/color/catalog';
import { SizeTheme } from '@molstar/graphics/theme/size';
import { BuiltInSizeThemes } from '@molstar/graphics/theme/size/catalog';
import { Theme } from '@molstar/graphics/theme/theme';
import { UnitsRepresentation } from '../units-representation.js';
import { ElementSphereMeshVisual, ElementSphereParams } from '../visual/element-sphere.js';

// An element sphere mesh drawn as spheres' meshes (impostors off): a mesh-only geometry update (another `sizeFactor`,
// `stride`) rebuilds the geometry and its invariant bounding sphere, `updateBoundingSphere`; the instance grid the
// culler reads its cells' and batches' spheres from (`calcInstanceGrid`, the invariant radius) must be that sphere's
// too, else an instance's sphere is outside the cell's sphere it is culled by and is dropped from the draw list
// (molstar#2098).

const registries = (() => {
  const colorThemeRegistry = ColorTheme.createRegistry();
  for (const p of Object.values(BuiltInColorThemes)) colorThemeRegistry.add(p as ColorTheme.Provider<any, any, any>);
  const sizeThemeRegistry = SizeTheme.createRegistry();
  for (const p of Object.values(BuiltInSizeThemes)) sizeThemeRegistry.add(p as SizeTheme.Provider<any, any>);
  return { colorThemeRegistry, sizeThemeRegistry };
})();

/** A context that takes the sphere visual's mesh (no `fragDepth`: no impostors) */
const graphics = { capabilities: { fragDepth: false } } as any;

async function load1cbs() {
  const file = path.resolve(import.meta.dirname, '../../../../../../data/examples/1cbs_updated.cif');
  const parsed = await CIF.parse(fs.readFileSync(file, 'utf8')).run();
  if (parsed.isError) throw new Error(parsed.message);
  const trajectory = await trajectoryFromMmCIF(parsed.result.blocks[0], parsed.result).run();
  return Structure.ofModel(trajectory.representative);
}

/** `visual` without its builder: drawn per group, the values of its render object read directly */
function perGroup<V extends object>(visual: V): V {
  return new Proxy(visual, { get: (t, k) => (k === 'builder' ? undefined : Reflect.get(t, k)) });
}

async function createMeshSpheres(structure: Structure, props: Partial<PD.Values<ElementSphereParams>> = {}) {
  const repr = UnitsRepresentation(
    'element sphere mesh',
    { graphics, ...registries } as any,
    () => ElementSphereParams,
    (id) => perGroup(ElementSphereMeshVisual(id)),
  );
  repr.setTheme(
    Theme.create(
      registries as any,
      { structure },
      { colorTheme: { name: 'uniform' }, sizeTheme: { name: 'physical' } },
    ),
  );
  const all = { ...PD.getDefaultValues(ElementSphereParams), tryUseImpostor: false, ...props };
  await repr.createOrUpdate(all, structure).run();
  return { repr, props: all };
}

/** the instance grid and the invariant sphere of each object's values */
function gridsOf(repr: { renderObjects: readonly any[] }) {
  return repr.renderObjects.map((o) => {
    const values = o.values as any;
    return {
      grid: values.instanceGrid.ref.value as any,
      sphere: values.invariantBoundingSphere.ref.value as any,
      version: values.instanceGrid.ref.version as number,
    };
  });
}

const Epsilon = 1e-2;

/**
 * How many instances' spheres (`invariantBoundingSphere` at each instance's center) are outside the cell sphere their
 * grid puts them in, and how many cell spheres are outside their batch's: 0 where the grid is about the geometry's
 * sphere as it is
 */
function outsideCount(repr: { renderObjects: readonly any[] }) {
  let cells = 0;
  let batches = 0;
  for (const { grid, sphere } of gridsOf(repr)) {
    const { cellSpheres, cellOffsets, cellTransform, cellCount, batchSpheres, batchOffsets, batchCell, batchCount } =
      grid;
    const cx = sphere.center[0],
      cy = sphere.center[1],
      cz = sphere.center[2];
    const r = sphere.radius;
    for (let i = 0; i < cellCount; ++i) {
      const s = i * 4;
      const x = cellSpheres[s],
        y = cellSpheres[s + 1],
        z = cellSpheres[s + 2],
        rad = cellSpheres[s + 3];
      for (let k = cellOffsets[i]; k < cellOffsets[i + 1]; ++k) {
        const o = k * 16;
        const px = cellTransform[o] * cx + cellTransform[o + 4] * cy + cellTransform[o + 8] * cz + cellTransform[o + 12];
        const py = cellTransform[o + 1] * cx + cellTransform[o + 5] * cy + cellTransform[o + 9] * cz + cellTransform[o + 13];
        const pz = cellTransform[o + 2] * cx + cellTransform[o + 6] * cy + cellTransform[o + 10] * cz + cellTransform[o + 14];
        const d = Math.sqrt((px - x) ** 2 + (py - y) ** 2 + (pz - z) ** 2);
        if (d + r > rad + Epsilon) cells += 1;
      }
    }
    for (let b = 0; b < batchCount; ++b) {
      const s = b * 4;
      const x = batchSpheres[s],
        y = batchSpheres[s + 1],
        z = batchSpheres[s + 2],
        rad = batchSpheres[s + 3];
      for (let k = batchOffsets[b]; k < batchOffsets[b + 1]; ++k) {
        const c = batchCell[k] * 4;
        const d = Math.sqrt(
          (cellSpheres[c] - x) ** 2 + (cellSpheres[c + 1] - y) ** 2 + (cellSpheres[c + 2] - z) ** 2,
        );
        if (d + cellSpheres[c + 3] > rad + Epsilon) batches += 1;
      }
    }
  }
  return { cells, batches };
}

/** the radius each grid's largest cell sphere holds (all of them where the grid is the geometry's sphere's) */
function cellRadii(repr: { renderObjects: readonly any[] }) {
  return gridsOf(repr).map(({ grid }) => {
    let max = 0;
    for (let i = 0; i < grid.cellCount; ++i) max = Math.max(max, grid.cellSpheres[i * 4 + 3]);
    return Math.round(max * 100) / 100;
  });
}

describe('element sphere mesh instance grid bounds', async () => {
  const structure = await load1cbs();

  it('rebuilds the culling grid when a mesh-only update changes its invariant sphere (sizeFactor 1 -> 8, stride 1 -> 2)', async () => {
    const { repr } = await createMeshSpheres(structure, { sizeFactor: 1, stride: 1 });
    const before = gridsOf(repr);
    expect(before.length).toBeGreaterThan(0);
    expect(outsideCount(repr)).toEqual({ cells: 0, batches: 0 });

    await repr.createOrUpdate({ sizeFactor: 8, stride: 2 }).run();
    const after = gridsOf(repr);
    // the mesh and its invariant sphere grew by the new size
    for (let i = 0; i < after.length; ++i) expect(after[i].sphere.radius).toBeGreaterThan(before[i].sphere.radius);
    // and every instance's sphere is inside the cell's and batch's sphere its grid holds it in
    expect(outsideCount(repr)).toEqual({ cells: 0, batches: 0 });
    // the grid is the one made at that size from scratch
    const fresh = await createMeshSpheres(structure, { sizeFactor: 8, stride: 2 });
    expect(cellRadii(repr)).toEqual(cellRadii(fresh.repr));
    const made = gridsOf(fresh.repr);
    for (let i = 0; i < after.length; ++i) {
      expect(after[i].grid.cellCount).toBe(made[i].grid.cellCount);
      expect(after[i].grid.cellSpheres.length).toBe(made[i].grid.cellSpheres.length);
      expect(after[i].sphere.radius).toBeCloseTo(made[i].sphere.radius);
    }

    repr.destroy();
    fresh.repr.destroy();
  });

  it('keeps the grid where an update leaves the mesh sphere the same', async () => {
    const { repr } = await createMeshSpheres(structure, { sizeFactor: 1, stride: 1 });
    const versions = () => gridsOf(repr).map((g) => g.version);
    const before = versions();
    // a prop of the draw alone: no bounds moved, no grid built again
    await repr.createOrUpdate({ emissive: 0.4 }).run();
    expect(versions()).toEqual(before);
    // the same size props: the sphere is the one the grid was built about
    await repr.createOrUpdate({ sizeFactor: 1, stride: 1 }).run();
    expect(versions()).toEqual(before);
    repr.destroy();
  });
});
