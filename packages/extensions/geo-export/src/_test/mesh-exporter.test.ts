/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Box3D } from '@molstar/core/math/geometry';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { RuntimeContext } from '@molstar/core/task';
import { Color } from '@molstar/core/util/color';
import { packIntToRGBArray } from '@molstar/core/util/number-packing';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ValueCell } from '@molstar/core/util/value-cell';
import { int32ToFloatBits } from '@molstar/graphics/geo/geometry/center-group';
import { CylinderStride } from '@molstar/graphics/geo/geometry/cylinders/cylinders';
import { LineStride } from '@molstar/graphics/geo/geometry/lines/lines';
import { sizeDataFactor } from '@molstar/graphics/geo/geometry/size-data';
import { ArenaSurface } from '@molstar/graphics/geo/geometry/arena-surface';
import { addSphere } from '@molstar/graphics/geo/geometry/mesh/builder/sphere';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { MeshBuilder } from '@molstar/graphics/geo/geometry/mesh/mesh-builder';
import { packSiteTypes } from '@molstar/graphics/gl/renderable/site-color';
import { createRenderObject } from '@molstar/graphics/gl/render-object';
import { describe, expect, it, vi } from 'vitest';
import { ObjExporter } from '../obj-exporter.js';
import { StlExporter } from '../stl-exporter.js';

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

  it("exports sticks each sized by its start's type", async () => {
    // two along x at y 0 and 5, from types 1 and 2 to types 2 and 0
    const data = new Float32Array(2 * CylinderStride);
    data.set([0, 0, 0, int32ToFloatBits(0), 1, 0, 0, 1, 3, 2, 1, packSiteTypes(1, 2)], 0);
    data.set([0, 5, 0, int32ToFloatBits(2), 1, 5, 0, 1, 3, 2, 3, packSiteTypes(2, 0)], CylinderStride);
    const tSize = new Uint8Array(3 * 4);
    [9, 1, 2].forEach((r, i) => packIntToRGBArray(r * sizeDataFactor, tSize, i * 4));
    const values = {
      dGeometryType: ValueCell.create('cylinders'),
      tCylinder: ValueCell.create({ array: data }),
      instanceCount: ValueCell.create(1),
      uVertexCount: ValueCell.create(4),
      sizeType: ValueCell.create('siteType'),
      tSize: ValueCell.create({ array: tSize }),
      uSizeFactor: ValueCell.create(1),
    };
    const exporter = new ObjExporter('sticks', Box3D.create(Vec3.create(0, 0, 0), Vec3.create(1, 5, 0)));
    let mesh: Mesh | undefined;
    const e = exporter as unknown as {
      addMeshWithColors: (input: { meshes: Mesh[] }) => Promise<void>;
      addCylinders: (values: unknown, graphics: unknown, ctx: RuntimeContext) => Promise<void>;
    };
    e.addMeshWithColors = async (input) => {
      mesh = input.meshes[0];
    };
    await e.addCylinders(values, undefined, RuntimeContext.Synchronous);
    const positions = mesh!.vertexBuffer.ref.value;
    const radii = [0, 0];
    for (let i = 0; i < mesh!.vertexCount; ++i) {
      const y = positions[i * 3 + 1];
      const stick = y < 2.5 ? 0 : 1;
      radii[stick] = Math.max(radii[stick], Math.hypot(y - stick * 5, positions[i * 3 + 2]));
    }
    expect(radii[0]).toBeCloseTo(1, 4);
    expect(radii[1]).toBeCloseTo(2, 4);
  });

  it('exports the balls of atoms without bonds at the size they are drawn at', async () => {
    const getRadius = async (bare: boolean | 'whole') => {
      const values = {
        dGeometryType: ValueCell.create('spheres'),
        dSites: ValueCell.create(false),
        tPositionGroup: ValueCell.create({ array: Float32Array.of(0, 0, 0, int32ToFloatBits(0)) }),
        instanceCount: ValueCell.create(1),
        uVertexCount: ValueCell.create(1),
        sizeType: ValueCell.create('uniform'),
        uSize: ValueCell.create(2),
        tSize: ValueCell.create({ array: new Uint8Array(4) }),
        uSizeFactor: ValueCell.create(0.25),
        lodLevels: ValueCell.create(Object.assign([[0, 1, 6, 4, 1]], { bare })),
      };
      const exporter = new ObjExporter('balls', Box3D.create(Vec3.create(-2, -2, -2), Vec3.create(2, 2, 2)));
      let mesh: Mesh | undefined;
      const e = exporter as unknown as {
        addMeshWithColors: (input: { meshes: Mesh[] }) => Promise<void>;
        addSpheres: (values: unknown, graphics: unknown, ctx: RuntimeContext) => Promise<void>;
      };
      e.addMeshWithColors = async (input) => {
        mesh = input.meshes[0];
      };
      await e.addSpheres(values, undefined, RuntimeContext.Synchronous);
      return Math.hypot(...mesh!.vertexBuffer.ref.value.slice(0, 3));
    };
    expect(await getRadius('whole')).toBeCloseTo(2, 4);
    expect(await getRadius(false)).toBeCloseTo(0.5, 4);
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

  it('writes an object as it was at the call though it is made anew into its own arrays meanwhile', async () => {
    const build = (count: number, y: number, mesh?: Mesh) => {
      const state = MeshBuilder.createState(64, 64, mesh);
      state.currentGroup = 0;
      for (let i = 0; i < count; ++i) addSphere(state, Vec3.create(i * 10, y, 0), 1, 1);
      return MeshBuilder.getMesh(state);
    };
    const props = PD.getDefaultValues(Mesh.Params);
    const object = (mesh: Mesh) =>
      createRenderObject(
        'mesh',
        Mesh.Utils.createValuesSimple(mesh, props, Color(0xff0000), 1),
        Mesh.Utils.createRenderableState(props),
        1,
      );
    const write = async (count?: number) => {
      const mesh = build(10, 0);
      const objects = [object(build(1, 0)), object(mesh)];
      const vertices = mesh.vertexBuffer.ref.value;
      const exporter = new StlExporter(Box3D.create(Vec3(), Vec3()));
      await exporter.addAll(objects, undefined as never, RuntimeContext.Synchronous, (i) => {
        if (i !== 1 || count === undefined) return;
        build(count, 100, mesh);
        ValueCell.update(objects[1].values.drawCount, mesh.triangleCount * 3);
        ValueCell.update(objects[1].values.uVertexCount, mesh.vertexCount);
        // into the same array
        expect(vertices[1]).toBeGreaterThan(50);
      });
      return (await exporter.getData()).stl;
    };
    const still = await write();
    expect(Buffer.compare(await write(9), still)).toBe(0);
    expect(Buffer.compare(await write(10), still)).toBe(0);
  });

  describe('surfaces in the vertex arena and textures', () => {
    const create = () => {
      const arena = new ArenaSurface('triangles');
      ValueCell.update(arena.active, true);
      const release = vi.fn();
      const hold = vi.spyOn(arena, 'hold').mockImplementation(() => release);
      const localIndices = new Uint32Array(3);
      const vertices = new Float32Array(12);
      vi.spyOn(arena, 'read').mockImplementation(
        async () => ({ vertices, normals: vertices, groups: vertices, vertexCount: 3, localIndices }) as never,
      );
      const object = {
        type: 'texture-mesh',
        state: { visible: true },
        values: {
          drawCount: ValueCell.create(3),
          instanceCount: ValueCell.create(1),
          uIsoVertexCapacity: ValueCell.create(256),
          meta: ValueCell.create({ arena }),
          colorType: ValueCell.create('volume'),
          tColorGrid: ValueCell.create({ name: 'grid' }),
        },
      };
      return { arena, object, hold, release };
    };
    const graphics = {
      compute: {},
      resources: { pending: { whenReady: async () => {} } },
      readTextureData: vi.fn(async () => ({ array: new Uint8Array(4), width: 1, height: 1 })),
    };
    const createExporter = () => {
      const exporter = new ObjExporter('arena', Box3D.create(Vec3(), Vec3()));
      const capacities: (number | undefined)[] = [];
      (exporter as any).addMeshWithColors = async (input: any) => {
        capacities.push(input.mesh.dataVertexCount);
      };
      return { exporter, capacities };
    };

    it('reads the color grids of all before the first is written', async () => {
      const { exporter } = createExporter();
      graphics.readTextureData.mockClear();
      const all = exporter.addAll(
        [create().object, create().object] as never,
        graphics as never,
        RuntimeContext.Synchronous,
      );
      expect(graphics.readTextureData).toHaveBeenCalledTimes(2);
      await all;
    });

    it('writes a surface extracted again meanwhile with its values of then', async () => {
      const { exporter, capacities } = createExporter();
      const [a, b] = [create(), create()];
      await exporter.addAll([a.object, b.object] as never, graphics as never, RuntimeContext.Synchronous, (i) => {
        if (i === 0) ValueCell.update(a.object.values.uIsoVertexCapacity, 512);
        if (i !== 1) return;
        ValueCell.update(b.object.values.uIsoVertexCapacity, 512);
        b.arena.reextracted();
      });
      expect(capacities).toEqual([256, 512]);
    });

    it('lets go of each once written, of all where the export is stopped', async () => {
      const { exporter } = createExporter();
      const all = [create(), create(), create()];
      const stopped = exporter.addAll(
        all.map((o) => o.object) as never,
        graphics as never,
        RuntimeContext.Synchronous,
        (i) => {
          if (i !== 1) return;
          expect(all.map((o) => o.release.mock.calls.length > 0)).toEqual([true, false, false]);
          throw new Error('stopped');
        },
      );
      await expect(stopped).rejects.toThrow('stopped');
      for (const { hold, release } of all)
        expect(release.mock.calls.length).toBeGreaterThanOrEqual(hold.mock.calls.length);
    });
  });
});
