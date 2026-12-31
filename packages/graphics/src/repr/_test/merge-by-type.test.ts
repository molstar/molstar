/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import { ValueCell } from '@molstar/core/util';
import { Color } from '@molstar/core/util/color';
import { ColorNames } from '@molstar/core/util/color/names';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { Spheres } from '@molstar/graphics/geo/geometry/spheres/spheres';
import { createRenderObject, type GraphicsRenderObject } from '@molstar/graphics/gl/render-object';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import type { LodLevelsValue } from '@molstar/graphics/gl/renderable';
import { type MergedEntry, mergeRenderObjectsByType } from '../merged.js';

function spheres(n: number) {
  const centers = new Float32Array(n * 3);
  for (let i = 0; i < n; i++) centers[i * 3] = i;
  const s = Spheres.create(centers, new Float32Array(n), n);
  const props = PD.getDefaultValues(Spheres.Params);
  const values = Spheres.Utils.createValuesSimple(s, props, ColorNames.orange, 1);
  return createRenderObject('spheres', values, Spheres.Utils.createRenderableState(props), -1);
}

/**
 * Runs `merge` and returns whether it checked the members again: the check (`canMergeRenderObjects`) calls
 * `Array.prototype.includes` (`isMergeableType`), the skip does not. `getMergeKey` caches its sorted keys, so `sort`
 * tells nothing.
 */
function checks(merge: () => void) {
  const includes = vi.spyOn(Array.prototype, 'includes');
  try {
    merge();
    return includes.mock.calls.length > 0;
  } finally {
    includes.mockRestore();
  }
}

/** a triangle whose levels of detail are ranges of its indices (a mesh's), the first to `boundary` */
function leveledMesh(boundary: number) {
  const vertices = new Float32Array([0, 0, 0, 1, 0, 0, 0, 1, 0]);
  const normals = new Float32Array([0, 0, 1, 0, 0, 1, 0, 0, 1]);
  const mesh = Mesh.create(vertices, new Uint32Array([0, 1, 2]), normals, new Float32Array(3), 3, 1);
  const props = PD.getDefaultValues(Mesh.Params);
  const values = Mesh.Utils.createValuesSimple(mesh, props, ColorNames.orange, 1);
  const levels = Object.assign(
    [
      [0, boundary, 0, 3],
      [boundary, Infinity, 0, 3],
    ],
    { pixelSize: 1, ranges: true },
  ) as unknown as LodLevelsValue;
  ValueCell.update(values.lodLevels, levels);
  return createRenderObject('mesh', values, Mesh.Utils.createRenderableState(props), -1);
}

describe('mergeRenderObjectsByType', () => {
  it('does not reuse a merged object holding a resource of another context', () => {
    const entries = [spheres(3), spheres(2)].map((renderObject, visual) => ({ visual, renderObject }));
    const graphics = { capabilities: {}, resources: { ownsTexture: () => true } } as unknown as GraphicsContext;
    const out: GraphicsRenderObject[] = [];
    let merged: Map<string, MergedEntry<number>> = mergeRenderObjectsByType(entries, new Map(), out);
    const object = out[0];
    merged = mergeRenderObjectsByType(entries, merged, out, false, false, graphics);
    expect(out).toEqual([object]);

    // a storage buffer in the merged object's own values, of a context `graphics` is not
    const buffer = { copyTo: () => {}, readAsync: async () => new ArrayBuffer(0) };
    (object.values as unknown as { [k: string]: unknown }).sForeign = ValueCell.create(buffer);
    const other = { capabilities: {}, resources: { ownsTexture: () => true } } as unknown as GraphicsContext;
    mergeRenderObjectsByType(entries, merged, out, false, false, other);
    expect(out.length).toBe(1);
    expect(out[0]).not.toBe(object);
  });

  it('merges meshes of the same level ranges with each other: a group a set of ranges', () => {
    const objects = [leveledMesh(50), leveledMesh(200), leveledMesh(50), leveledMesh(200)];
    const entries = objects.map((renderObject, visual) => ({ visual, renderObject }));
    const out: GraphicsRenderObject[] = [];
    const merged = mergeRenderObjectsByType(entries, new Map(), out);
    // two merged objects, a set of ranges each: not the four left unmerged for one that differs
    expect(out.length).toBe(2);
    expect(merged.size).toBe(2);
    expect(out.every((o) => !objects.includes(o))).toBe(true);
  });

  it('does not merge objects of different uniform colors: an object draws one', () => {
    const colored = (color: Color) => {
      const s = Spheres.create(new Float32Array(6), new Float32Array(2), 2);
      const props = PD.getDefaultValues(Spheres.Params);
      const values = Spheres.Utils.createValuesSimple(s, props, color, 1);
      return createRenderObject('spheres', values, Spheres.Utils.createRenderableState(props), -1);
    };
    const objects = [colored(ColorNames.orange), colored(ColorNames.blue), colored(ColorNames.orange)];
    expect(objects[0].values.colorType.ref.value).toBe('uniform');
    const entries = objects.map((renderObject, visual) => ({ visual, renderObject }));
    const out: GraphicsRenderObject[] = [];
    mergeRenderObjectsByType(entries, new Map(), out);
    expect(out.length).toBe(3);
    // of one color they merge; a color set in place is seen
    Color.toArrayNormalized(ColorNames.orange, objects[1].values.uColor.ref.value, 0);
    ValueCell.update(objects[1].values.uColor, objects[1].values.uColor.ref.value);
    const merged = mergeRenderObjectsByType(entries, new Map(), out);
    expect(out.length).toBe(1);
    // and a merged member's color set to another: checked again, not kept merged
    Color.toArrayNormalized(ColorNames.blue, objects[2].values.uColor.ref.value, 0);
    ValueCell.update(objects[2].values.uColor, objects[2].values.uColor.ref.value);
    mergeRenderObjectsByType(entries, merged, out);
    expect(out.length).toBe(3);
  });

  it('skips the merge check for the same members, unchanged since it passed (perf-audit-2 07/P17)', () => {
    const entries = [spheres(3), spheres(2), spheres(4)].map((renderObject, visual) => ({ visual, renderObject }));
    const out: GraphicsRenderObject[] = [];
    let merged: Map<string, MergedEntry<number>> = mergeRenderObjectsByType(entries, new Map(), out);
    expect(out.length).toBe(1);
    const object = out[0];

    expect(
      checks(() => {
        merged = mergeRenderObjectsByType(entries, merged, out);
      }),
    ).toBe(false);
    expect(out).toEqual([object]);

    // a member whose defines changed is checked again: here it no longer merges
    ValueCell.update(entries[1].renderObject.values.dXrayShaded, 'on');
    merged = mergeRenderObjectsByType(entries, merged, out);
    expect(out.length).toBe(3);
    expect(merged.size).toBe(0);
  });

  it('does not check again after a visual update that changes nothing it reads (perf-audit-3 07/P17)', () => {
    const entries = [spheres(3), spheres(2), spheres(4)].map((renderObject, visual) => ({ visual, renderObject }));
    const out: GraphicsRenderObject[] = [];
    let merged: Map<string, MergedEntry<number>> = mergeRenderObjectsByType(entries, new Map(), out);
    const object = out[0];
    const props = PD.getDefaultValues(Spheres.Params);
    // what every update of a visual runs (a recolor, a new alpha): `uLod`, `lodLevels` set again
    const update = (p = props) => {
      for (const { renderObject } of entries) {
        Spheres.Utils.updateValues(renderObject.values as any, p);
        ValueCell.update(renderObject.values.lodLevels, renderObject.values.lodLevels.ref.value);
      }
    };

    for (let i = 0; i < 3; i++) {
      update();
      expect(
        checks(() => {
          merged = mergeRenderObjectsByType(entries, merged, out);
        }),
      ).toBe(false);
    }
    update({ ...props, alpha: 0.5 });
    expect(
      checks(() => {
        merged = mergeRenderObjectsByType(entries, merged, out);
      }),
    ).toBe(false);
    expect(out).toEqual([object]);

    // a new LOD is read by the check: checked again, and still mergeable
    update({ ...props, lod: Vec3.create(1, 100, 0) });
    expect(
      checks(() => {
        merged = mergeRenderObjectsByType(entries, merged, out);
      }),
    ).toBe(true);
    expect(out).toEqual([object]);

    // so are new levels of detail (compared by value, not by the cell's version)
    for (const { renderObject } of entries) {
      ValueCell.update(renderObject.values.lodLevels, [[0, 50, 1, 1, 1, 1, 0, 50]] as never);
    }
    expect(
      checks(() => {
        merged = mergeRenderObjectsByType(entries, merged, out);
      }),
    ).toBe(true);
    for (const { renderObject } of entries) {
      ValueCell.update(renderObject.values.lodLevels, renderObject.values.lodLevels.ref.value);
    }
    expect(
      checks(() => {
        merged = mergeRenderObjectsByType(entries, merged, out);
      }),
    ).toBe(false);
  });

  it('checks again when any `*Type` cell the merge check reads is set (perf-audit-3 07/P17)', () => {
    const entries = [spheres(3), spheres(2)].map((renderObject, visual) => ({ visual, renderObject }));
    const values = entries[0].renderObject.values as unknown as Record<string, ValueCell<any>>;
    // every `*Type` cell of a member other than the defines (watched as all `d*` are): the ones `canMergeValues`
    // (gl/renderable/merged.ts) reads, and those it does not (`markerType` only shapes the merged layout, in `sync`).
    // A new `*Type` cell fails here until it is put in one of the lists (and in `MergeTypeKeys` if read).
    const read = [
      'colorType',
      'sizeType',
      'overpaintType',
      'transparencyType',
      'emissiveType',
      'substanceType',
      'clippingType',
      'wiggleType',
    ];
    const notRead = ['markerType', 'tSiteType', 'uColorIndexType', 'uSizeIndexType'];
    expect(
      Object.keys(values)
        .filter((k) => k.endsWith('Type') && !/^d[A-Z]/.test(k))
        .sort(),
    ).toEqual([...read, ...notRead].sort());

    const out: GraphicsRenderObject[] = [];
    let merged: Map<string, MergedEntry<number>> = mergeRenderObjectsByType(entries, new Map(), out);
    for (const k of [...read, ...notRead]) {
      ValueCell.update(values[k], values[k].ref.value);
      expect(
        checks(() => {
          merged = mergeRenderObjectsByType(entries, merged, out);
        }),
        k,
      ).toBe(read.includes(k));
    }
  });
});
