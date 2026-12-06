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
});
