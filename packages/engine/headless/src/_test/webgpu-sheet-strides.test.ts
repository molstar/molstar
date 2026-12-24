/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// @module-tag medium

import { mkdirSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { describe, expect, it, vi } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CustomProperties } from '@molstar/model/model/custom-property';
import { type ParticleList, ParticleSites, type ParticleTarget } from '@molstar/model/model/particles/particle-list';
import type { MergedGraphicsRenderObject } from '@molstar/graphics/gl/render-object';
import { LodView, type LodLevelsValue } from '@molstar/graphics/gl/renderable';
import type { WebGPUContext } from '@molstar/graphics/gl/webgpu/context';
import { ParticleTargetRepresentationParams } from '@molstar/graphics/repr/particles/representation/target/common';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { ParticlesRegistry } from '@molstar/engine/particles-registry';
import { PluginStateTransform, PluginStateObject as SO } from '@molstar/engine/state/objects';
import { ParticlesRepresentation3D } from '@molstar/engine/state/transforms/particles/representation';
import { ParticleTileSetFromList, ParticleTilesView } from '@molstar/engine/state/transforms/particles/tiles';
import { drawSettled, getLevelChange } from './level-change.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';
import { png } from './png.js';

// A large sheet beside compact targets, in one page store: each member's strides by its own layout's dimension (a
// sheet's 5, 20, 100; a compact target's 10, 100, 1000) on the store's shared ranges.
//
// The measurement (images near and whole, tinted by level and not; the popping metric on a dolly; frame time; the
// spheres drawn by member): `MOLSTAR_SHEET_STRIDES_OUT=<folder> pnpm test:native -- medium
// packages/plugin/headless/src/_test/webgpu-sheet-strides.test.ts` writes them to the folder (`figures.json`, PNGs).

const Size = 256;
const Out = process.env.MOLSTAR_SHEET_STRIDES_OUT;

const ListOf = PluginStateTransform.BuiltIn({
  name: 'test-sheet-strides-list-of',
  from: SO.Root,
  to: SO.Particle.List,
  params: { list: PD.Value<ParticleList>(undefined as any, { isHidden: true }) },
})({
  apply: ({ params }) => new SO.Particle.List(params.list, { label: 'sheet and blobs' }),
});

/**
 * sites of radius 3 Å on a lattice `nx` by `ny` by `nz`, 4 Å apart, about the origin, in their spatial order (as a pack
 * writes them: row by row, a stride of the data's order leaves stripes where rows and stride share a factor)
 */
function lattice(nx: number, ny: number, nz: number): ParticleTarget {
  const n = nx * ny * nz;
  const positions = new Float32Array(n * 3);
  for (let i = 0; i < n; ++i) {
    const x = i % nx;
    const y = Math.floor(i / nx) % ny;
    const z = Math.floor(i / (nx * ny));
    positions.set([(x - (nx - 1) / 2) * 4, (y - (ny - 1) / 2) * 4, (z - (nz - 1) / 2) * 4], i * 3);
  }
  const sites: ParticleSites = { count: n, positions, radii: new Float32Array(n).fill(3) };
  return { kind: 'sites', sites: ParticleSites.inSpatialOrder(sites) };
}

/** The sheet's side (sites; rows of 253: every stride-th site not a column of the lattice), the blobs' rows */
const SheetSide = 253;
const BlobSide = 16;
const BlobRows = 6;
const BlobSpacing = 100;
/** where the blobs start: beside the sheet (1,012 Å across, about the origin), on its plane */
const BlobOrigin = Vec3.create(560, -250, 0);

/** one copy of a sheet of 253² sites and 6² copies of a compact blob of 16³ sites beside it */
function createList(): ParticleList {
  const blobs = BlobRows * BlobRows;
  const count = 1 + blobs;
  const coordinates = new Float32Array(count * 3);
  const targets = new Int32Array(count);
  for (let i = 0; i < blobs; ++i) {
    coordinates.set(
      [
        BlobOrigin[0] + (i % BlobRows) * BlobSpacing,
        BlobOrigin[1] + Math.floor(i / BlobRows) * BlobSpacing,
        BlobOrigin[2],
      ],
      (i + 1) * 3,
    );
    targets[i + 1] = 1;
  }
  return {
    label: 'sheet and blobs',
    count,
    coordinates,
    targets,
    targetInfo: new Map([
      [0, { name: 'sheet' }],
      [1, { name: 'blob' }],
    ]),
    targetMapping: new Map([
      [0, lattice(SheetSide, SheetSide, 1)],
      [1, lattice(BlobSide, BlobSide, BlobSide)],
    ]),
    getParticleLabel: (i: number) => `particle ${i}`,
    sourceData: { kind: 'test', name: 'test', data: {} },
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
  } as ParticleList;
}

type Canvas = NonNullable<Awaited<ReturnType<typeof createWebGPUPlugin>>['canvas3d']>;

/** a plugin on WebGPU with the list drawn as targets with levels by size on screen (the default pixel size) */
async function withScene(run: (canvas: Canvas, objects: MergedGraphicsRenderObject[]) => Promise<void>) {
  const spec = DefaultPluginSpec();
  const plugin = await createWebGPUPlugin(
    { ...spec, registry: [...(spec.registry ?? []), ...ParticlesRegistry] },
    { width: Size, height: Size },
  );
  if (typeof ImageData === 'undefined') {
    vi.stubGlobal(
      'ImageData',
      class {
        constructor(
          readonly data: Uint8ClampedArray,
          readonly width: number,
          readonly height: number,
        ) {}
      },
    );
  }
  try {
    await plugin.init();
    const canvas = plugin.canvas3d!;
    canvas.setProps({
      camera: { ...canvas.props.camera, mode: 'perspective' },
      cameraFog: { name: 'off', params: {} },
      multiSample: { mode: 'off' } as never,
      postprocessing: { occlusion: { name: 'off', params: {} }, outline: { name: 'off', params: {} } },
      marking: { enabled: false } as never,
    });
    const data = await plugin.build().toRoot().apply(ListOf, { list: createList() }).commit();
    // a tile view of the list's slots: drawn by the page store
    const tiles = await plugin.build().to(data.ref).apply(ParticleTileSetFromList, { cells: 2 }).commit();
    const view = await plugin
      .build()
      .to(tiles.ref)
      .apply(ParticleTilesView, { tiles: { name: 'ids', params: { ids: '0-7' } }, frame: 0, slots: true })
      .commit();
    const structure = {
      ...PD.getDefaultValues(ParticleTargetRepresentationParams).structure,
      siteColor: { name: 'off', params: {} },
    };
    const repr = await plugin
      .build()
      .to(view.ref)
      .apply(ParticlesRepresentation3D, {
        type: { name: 'target', params: { structure } },
        colorTheme: { name: 'particle-entity', params: {} },
      } as never)
      .commit();
    await run(canvas, repr.data!.repr.renderObjects as MergedGraphicsRenderObject[]);
    await plugin.build().delete(data.ref).commit();
  } finally {
    plugin.dispose();
  }
}

/** the store's members' levels, by their item count (the sheet's 253², a blob's 16³) */
function memberLevels(objects: MergedGraphicsRenderObject[]) {
  const stores = objects.filter((o) => o.merged?.source?.paged);
  const levels = new Map<number, LodLevelsValue>();
  for (const o of stores) {
    for (const m of o.merged.records) {
      const v = m.lodLevels?.ref.value as LodLevelsValue | undefined;
      if (v?.length) levels.set(Math.round(v[0][2] / 6) * v[0][4], v);
    }
  }
  return { stores, levels };
}

const sheetCount = SheetSide * SheetSide;
const blobCount = BlobSide ** 3;

/** the sheet's middle, the blobs' middle, all of it */
const views = {
  near: { center: Vec3.create(500, 0, 0), distance: 260 },
  whole: { center: Vec3.create(277, 0, 0), distance: 800 },
};

describe.skipIf(!WebGPU.module)('a sheet beside compact targets in one page store on WebGPU', () => {
  it(
    "draws the sheet near without holes, each member's levels at strides by its own dimension on its own ranges, one store",
    { tags: ['medium'] },
    async () => {
      await withScene(async (canvas, objects) => {
        // after the first frames (the camera reset to the scene as it is added)
        await drawSettled(canvas);
        canvas.camera.setState(canvas.camera.getFocus(views.near.center, views.near.distance), 0);
        const luma = await drawSettled(canvas);
        // the image's left part is the sheet's (at level 2, stride 12 by its dimension): the background shows through
        // nowhere (by the compact chain's stride 49, a third of it)
        expect(backgroundShare(luma, 8, 110, 8, 248)).toBeLessThan(0.01);
        const { stores, levels } = memberLevels(objects);
        expect(stores).toHaveLength(1);
        const sheet = levels.get(sheetCount)!;
        const blob = levels.get(blobCount)!;
        // measured first: its figures for the chain's strides too (the sources before the change, this test then red)
        if (Out) await measure(canvas, sheet, blob);
        expect(sheet.map((l) => l[4])).toEqual([1, 4, 12, 48]);
        expect(blob.map((l) => l[4])).toEqual([1, 7, 49, 343]);
        // each its own ranges: level 1 from one start (level 0's spheres, the same for both), the coarser by its own
        expect(sheet[1][0]).toBeCloseTo(blob[1][0], 9);
        expect(sheet[2][0]).not.toBeCloseTo(blob[2][0], 3);
        expect((canvas.graphics as WebGPUContext).takeErrors?.() ?? []).toEqual([]);
      });
    },
    600_000,
  );
});

/** the share of the pixels of columns `[x0, x1)` and rows `[y0, y1)` of an image's luma that are the background's (white) */
function backgroundShare(luma: Float32Array, x0: number, x1: number, y0: number, y1: number) {
  let background = 0;
  for (let y = y0; y < y1; ++y) for (let x = x0; x < x1; ++x) if (luma[y * Size + x] > 0.99) background += 1;
  return background / ((x1 - x0) * (y1 - y0));
}

/** the images, the popping metric on a dolly, frame time and the spheres drawn, into `Out` */
async function measure(canvas: Canvas, sheet: LodLevelsValue, blob: LodLevelsValue) {
  mkdirSync(Out!, { recursive: true });
  const graphics = canvas.graphics as WebGPUContext;
  const setView = (v: { center: Vec3; distance: number }) =>
    canvas.camera.setState(canvas.camera.getFocus(v.center, v.distance), 0);
  const figures: Record<string, unknown> = {};

  for (const [name, view] of Object.entries(views)) {
    setView(view);
    for (const debugLevels of [false, true]) {
      canvas.setProps({ renderer: { ...canvas.props.renderer, debugLevels } });
      await drawSettled(canvas, 8);
      const { data } = await graphics.readDrawingBuffer();
      writeFileSync(join(Out!, `${name}${debugLevels ? '-levels' : ''}.png`), png(data, Size, Size));
    }
    canvas.setProps({ renderer: { ...canvas.props.renderer, debugLevels: false } });
    // frame time: the wall clock of a frame drawn and done, the median of 15
    const times: number[] = [];
    let time = now();
    for (let i = 0; i < 15; ++i) {
      const t = performance.now();
      canvas.requestDraw();
      canvas.tick((time += 100) as now.Timestamp, { isSynchronous: true });
      await graphics.waitForGpuCommandsComplete();
      times.push(performance.now() - t);
    }
    times.sort((a, b) => a - b);
    figures[`${name}FrameMs`] = times[7];
    figures[`${name}Spheres`] = drawnSpheres(canvas, sheet, blob);
  }

  // the popping metric: from near the sheet to beyond the whole, 1.4 times a frame
  const dolly = await getLevelChange(
    canvas,
    (i) => setView({ center: views.near.center, distance: views.near.distance * Math.pow(1.4, i) }),
    10,
  );
  figures.dolly = {
    levels: dolly.levels.map((c) => +c.mean.toFixed(3)),
    sum: +dolly.levels.reduce((s, c) => s + c.mean, 0).toFixed(3),
    max: +Math.max(...dolly.levels.map((c) => c.mean)).toFixed(3),
    floor: +Math.max(...dolly.floors.map((c) => c.mean)).toFixed(3),
  };
  figures.strides = { sheet: sheet.map((l) => l[4]), blob: blob.map((l) => l[4]) };
  writeFileSync(join(Out!, 'figures.json'), JSON.stringify(figures, undefined, 2));
}

/**
 * The spheres the view draws by member, by the store's rule at each copy's centre (its view depth, without the spread
 * and the frustum: every copy here is in view at the whole view, the sheet one copy): a model, not a read-back
 */
function drawnSpheres(canvas: Canvas, sheet: LodLevelsValue, blob: LodLevelsValue) {
  const { camera } = canvas;
  const view = LodView.set(LodView(), camera.projection, Size, false);
  const range: number[] = [];
  const depth = (p: Vec3) => {
    const v = camera.view;
    return -(v[2] * p[0] + v[6] * p[1] + v[10] * p[2] + v[14]);
  };
  const spheresAt = (levels: LodLevelsValue, d: number) => {
    for (let j = 0; j < levels.length; ++j) {
      const [min, max] = LodView.getRange(levels, j, view, range);
      if (d >= min && d < max) return { level: j, spheres: levels[j][2] / 6 };
    }
    return { level: -1, spheres: 0 };
  };
  const sheetAt = spheresAt(sheet, depth(Vec3.create(0, 0, 0)));
  let blobs = 0;
  const blobLevels = new Array(4).fill(0);
  for (let i = 0; i < BlobRows * BlobRows; ++i) {
    const p = Vec3.create(
      BlobOrigin[0] + (i % BlobRows) * BlobSpacing,
      BlobOrigin[1] + Math.floor(i / BlobRows) * BlobSpacing,
      BlobOrigin[2],
    );
    const at = spheresAt(blob, depth(p));
    blobs += at.spheres;
    if (at.level >= 0) blobLevels[at.level] += 1;
  }
  return { sheet: sheetAt, blobs, blobLevels };
}
