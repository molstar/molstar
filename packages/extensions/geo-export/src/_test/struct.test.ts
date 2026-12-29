/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { readFileSync } from 'node:fs';
import { Sphere3D } from '@molstar/core/math/geometry';
import type { GraphicsRenderObject } from '@molstar/graphics/gl/render-object';
import type { StructExtension, StructFile, StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { standInCanvasHost } from '@molstar/struct-plugin/testing-canvas';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { GeometryExport } from '../struct.js';

// Geometry export in Struct* (`export.geometry`, the extension's): over a stand-in view that hands out the render
// objects the engine built for 1CBS (geometry needs no WebGL to read; only texture meshes do). No network.

/** The engine, for the test only: the render objects a canvas would hold. */
let engine: {
  managers: {
    structure: {
      hierarchy: {
        current: {
          structures: {
            cell: { obj?: { data: { boundary: { sphere: Sphere3D } } } };
            components: { representations: { cell: { obj?: { data: { repr: { renderObjects: unknown[] } } } } }[] }[];
          }[];
        };
      };
    };
  };
};
const Probe: StructExtension = {
  id: 'test-engine-probe',
  title: 'The engine, for the test',
  engineHook(ctx) {
    engine = ctx.engine as never;
  },
};

let plugin: StructPlugin;
let standIn: ReturnType<typeof standInCanvasHost>;
beforeAll(async () => {
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [GeometryExport, Probe],
  });
  const cif = readFileSync(new URL('../../../../../data/examples/1cbs_updated.cif', import.meta.url), 'utf8');
  const r = await plugin.api.data.loadData({ data: cif, format: 'mmcif' }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  await plugin.settle();
});
afterAll(() => plugin.dispose());

function renderObjects(): GraphicsRenderObject[] {
  return engine.managers.structure.hierarchy.current.structures.flatMap((s) =>
    s.components.flatMap((c) =>
      c.representations.flatMap((r) => [...((r.cell.obj?.data.repr.renderObjects ?? []) as GraphicsRenderObject[])]),
    ),
  );
}

/** The stand-in view, handing out `objects` and the structure's sphere. */
async function attach(objects: GraphicsRenderObject[]) {
  standIn = standInCanvasHost();
  const sphere = engine.managers.structure.hierarchy.current.structures[0].cell.obj!.data.boundary.sphere;
  Object.assign(standIn.canvas3d, {
    getRenderObjects: () => objects,
    holdFinestLevels: async () => () => {},
    boundingSphereVisible: Sphere3D.clone(sphere),
    graphics: undefined,
  });
  await plugin.attachCanvas(standIn.host);
}

const exportAs = async (args: object) => {
  const r = await plugin.commands.run('export.geometry' as never, args as never, { origin: 'person' });
  if (!r.ok) throw Object.assign(new Error(r.message), { code: r.detail?.code ?? r.code });
  return r.value as StructFile;
};

describe('export.geometry (the geo-export extension for Struct*)', () => {
  it('no view: blocked with the reason', async () => {
    expect(plugin.commands.describe('export.geometry')).toMatchObject({
      available: false,
      reason: 'No view is attached',
    });
  });

  it('what is shown as GLB, STL, OBJ (a zip with its materials) and USDZ, named for the entry; no step', async () => {
    const objects = renderObjects();
    expect(objects.length).toBeGreaterThan(0);
    await attach(objects);
    expect(plugin.commands.describe('export.geometry')).toEqual({ available: true });
    const steps = plugin.models.history.steps.value.length;
    const glb = await exportAs({ format: 'glb' });
    expect(glb).toMatchObject({ name: '1CBS.glb', type: 'model/gltf-binary' });
    expect(new TextDecoder().decode(glb.bytes.slice(0, 4))).toBe('glTF');
    expect(plugin.models.history.steps.value.length).toBe(steps);
    const stl = await exportAs({ format: 'stl', name: 'print me' });
    expect(stl.name).toBe('print_me.stl');
    expect(stl.bytes.length).toBeGreaterThan(84);
    expect((await exportAs({ format: 'obj' })).name).toBe('1CBS.zip');
    expect((await exportAs({ format: 'usdz' })).name).toBe('1CBS.usdz');
    plugin.detachCanvas();
  });

  it('nothing shown: said, nothing written (EC-196)', async () => {
    await attach(renderObjects().map((o) => ({ ...o, state: { ...o.state, visible: false } }) as GraphicsRenderObject));
    await expect(exportAs({})).rejects.toMatchObject({
      code: 'struct.export.nothing',
      message: 'Nothing is shown to export',
    });
    plugin.detachCanvas();
  });
});
