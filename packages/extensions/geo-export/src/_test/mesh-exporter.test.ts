/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Box3D } from '@molstar/core/math/geometry';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { RuntimeContext } from '@molstar/core/task';
import { packIntToRGBArray } from '@molstar/core/util/number-packing';
import { ValueCell } from '@molstar/core/util/value-cell';
import { int32ToFloatBits } from '@molstar/graphics/geo/geometry/center-group';
import { LineStride } from '@molstar/graphics/geo/geometry/lines/lines';
import { sizeDataFactor } from '@molstar/graphics/geo/geometry/size-data';
import type { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { describe, expect, it } from 'vitest';
import { ObjExporter } from '../obj-exporter.js';

describe('mesh exporter', () => {
  it('exports lines as cylinders each sized by its group (its bits in the line data)', async () => {
    // two lines along x, of groups 0 and 1 (sized 1 and 2), at y 0 and 5
    const data = new Float32Array(2 * LineStride);
    data.set([0, 0, 0, int32ToFloatBits(0), 1, 0, 0, 0], 0);
    data.set([0, 5, 0, int32ToFloatBits(1), 1, 5, 0, 0], LineStride);
    const tSize = new Uint8Array(2 * 4);
    packIntToRGBArray(1 * sizeDataFactor, tSize, 0);
    packIntToRGBArray(2 * sizeDataFactor, tSize, 4);
    const values = {
      tLine: ValueCell.create({ array: data }),
      instanceCount: ValueCell.create(1),
      sizeType: ValueCell.create('group'),
      tSize: ValueCell.create({ array: tSize }),
      uSizeFactor: ValueCell.create(1),
    };
    const exporter = new ObjExporter('lines', Box3D.create(Vec3.create(0, 0, 0), Vec3.create(1, 5, 0)));
    const e = exporter as unknown as {
      options: { linesAsTriangles: boolean };
      addMeshWithColors: (input: { meshes: Mesh[]; vertexMapping: number[] }) => Promise<void>;
      addLineSegments: (values: unknown, lineCount: number, graphics: unknown, ctx: RuntimeContext) => Promise<void>;
    };
    e.options.linesAsTriangles = true;
    let added: { meshes: Mesh[]; vertexMapping: number[] } | undefined;
    e.addMeshWithColors = async (input) => {
      added = input;
    };
    await e.addLineSegments(values, 2, undefined, RuntimeContext.Synchronous);

    // each cylinder's radius: its vertices' farthest from its line
    const [mesh] = added!.meshes;
    const positions = mesh.vertexBuffer.ref.value;
    const radii = [0, 0];
    for (let i = 0; i < mesh.vertexCount; ++i) {
      const line = added!.vertexMapping[i] / 2;
      const y = positions[i * 3 + 1] - (line === 0 ? 0 : 5);
      const z = positions[i * 3 + 2];
      radii[line] = Math.max(radii[line], Math.hypot(y, z));
    }
    expect(radii[0]).toBeCloseTo(0.03, 4);
    expect(radii[1]).toBeCloseTo(0.06, 4);
  });

  it('exports the finest level of detail made of a mesh alone, and no geometry that is a coarser level', async () => {
    const exporter = new ObjExporter('levels', Box3D.create(Vec3.create(0, 0, 0), Vec3.create(1, 1, 1)));
    const e = exporter as unknown as {
      addMeshWithColors: (input: { mesh: { indices: Uint32Array; drawCount: number } }) => Promise<void>;
    };
    const added: { indices: number[]; drawCount: number }[] = [];
    e.addMeshWithColors = async (input) => {
      added.push({ indices: Array.from(input.mesh.indices), drawCount: input.mesh.drawCount });
    };
    const levels = (value: number[][]) => Object.assign(value, { pixelSize: 1, ranges: true, fade: 0 });
    const Whole = 0x7fffffff;
    const object = (lodLevels: unknown) => ({
      type: 'mesh',
      state: { visible: true },
      values: {
        aPosition: ValueCell.create(new Float32Array(18)),
        aNormal: ValueCell.create(new Float32Array(18)),
        aGroup: ValueCell.create(new Float32Array(6)),
        // two levels in one buffer: two triangles, then one
        elements: ValueCell.create(new Uint32Array([0, 1, 2, 2, 1, 3, 4, 5, 0])),
        uVertexCount: ValueCell.create(6),
        drawCount: ValueCell.create(9),
        instanceCount: ValueCell.create(1),
        meta: ValueCell.create({}),
        lodLevels: ValueCell.create(lodLevels),
      },
    });
    const add = (lodLevels: unknown) =>
      exporter.add(object(lodLevels) as never, undefined as never, RuntimeContext.Synchronous);

    // levels that are ranges of the indices: the finest alone
    await add(
      levels([
        [0, 4, 6, 1, 1, 0],
        [4, Infinity, 3, 1, 1, 6],
      ]),
    );
    expect(added).toEqual([{ indices: [0, 1, 2, 2, 1, 3], drawCount: 6 }]);
    // the finest not made (nothing of it): the next one
    await add(
      levels([
        [0, 4, 0, 1, 1, 0],
        [4, Infinity, 3, 1, 1, 6],
      ]),
    );
    expect(added[1]).toEqual({ indices: [4, 5, 0], drawCount: 3 });
    // none: all of it
    await add([]);
    expect(added[2].drawCount).toBe(9);

    // a geometry that is one level: drawn before its range (the finest made of what it shows), exported
    await add(
      levels([
        [4, Infinity, Whole, 1, 1, 0],
        [0, 4, Whole, 1, 1, 0],
      ]),
    );
    expect(added.length).toBe(4);
    // a finer one drawn before its range: not exported, nor one not drawn at all
    await add(
      levels([
        [4, Infinity, Whole, 1, 1, 0],
        [0, 4, 0, 1, 1, 0],
      ]),
    );
    await add(levels([[0, 4, 0, 1, 1, 0]]));
    expect(added.length).toBe(4);
    // the finest level's geometry, drawn
    await add(levels([[0, 4, Whole, 1, 1, 0]]));
    expect(added.length).toBe(5);
  });
});
