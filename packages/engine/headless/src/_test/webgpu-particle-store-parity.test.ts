/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { OrderedSet } from '@molstar/core/data/int';
import { PCG } from '@molstar/core/data/util/hash-functions';
import { Box3D } from '@molstar/core/math/geometry';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { Task } from '@molstar/core/task';
import { Color } from '@molstar/core/util/color';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { ValueCell } from '@molstar/core/util/value-cell';
import { BoundingSphereHelper } from '@molstar/debug-helpers-extension/bounding-sphere-helper';
import { ObjExporter } from '@molstar/geo-export-extension/obj-exporter';
import { ArenaSurface } from '@molstar/graphics/geo/geometry/arena-surface';
import { Renderer } from '@molstar/graphics/gl/renderer';
import { Scene } from '@molstar/graphics/gl/scene';
import type { WebGPUContext } from '@molstar/graphics/gl/webgpu/context';
import { getMergedMembers, isMergedRenderObject } from '@molstar/graphics/gl/render-object';
import { ParticleTargetRepresentationProvider } from '@molstar/graphics/repr/particles/representation/target/representation';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { BuiltInColorThemes } from '@molstar/graphics/theme/color/catalog';
import { SizeTheme } from '@molstar/graphics/theme/size';
import { Particle, type ParticleList, type ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { ParticleNesting } from '@molstar/model/model/particles/particle-nesting';
import { ParticleSlots } from '@molstar/model/model/particles/particle-slots';
import { ParticleTiles } from '@molstar/model/model/particles/particle-tiles';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { drawSettled } from './level-change.js';
import { WebGPU } from './webgpu-module.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';

// What a page store's list shares with one off it beyond its plain picture (particle-store.md §5): the layers of a loci,
// the caps of cut surfaces, its copies as the geometry export and the debug helpers read them.

const Side = 4;
const Step = 45;
const Size = 200;
const Center = Vec3.create(1.5 * Step, 1.5 * Step, 0);

/** a wound chain with a trace: spheres, a ribbon, a closed surface */
function createMolecule(k: number, count = 80): ParticleTarget {
  const n = 24;
  const pcg = new PCG(3 + k);
  const at = Float32Array.from({ length: n * 3 }, (_, v) => {
    const i = Math.floor(v / 3);
    const a = i * 0.55 + k;
    return [(i - n / 2) * 0.9, Math.sin(a) * (5 + k * 2), Math.cos(a) * 6][v % 3];
  });
  return {
    kind: 'sites',
    sites: {
      count,
      positions: Float32Array.from(
        { length: count * 3 },
        (_, v) => at[(Math.floor(v / 3) % n) * 3 + (v % 3)] + (pcg.float() - 0.5) * 6,
      ),
      radii: new Float32Array(count).fill(1.8),
      elements: Uint8Array.from({ length: count }, (_, i) => [6, 7, 8][i % 3]),
      trace: {
        count: n,
        positions: at,
        directions: Float32Array.from({ length: n * 3 }, (_, v) => [0, 1, 0][v % 3]),
        kinds: Uint8Array.from({ length: n }, (_, i) => (i < 12 ? 1 : 0)),
        caps: Uint8Array.from({ length: n }, (_, i) => (i === 0 ? 1 : i === n - 1 ? 2 : 0)),
        before: Uint8Array.from({ length: n }, (_, i) => Math.min(2, i)),
        after: Uint8Array.from({ length: n }, (_, i) => Math.min(2, n - 1 - i)),
      },
    },
    center: Vec3.create(1, 2, 0),
  } as ParticleTarget;
}

/** a sheet of turned copies of two targets, in no order of their place */
function createSheet(spheres?: number): ParticleList {
  const count = Side * Side;
  const coordinates = new Float32Array(count * 3);
  const rotations = new Float32Array(count * 4);
  const targets = new Int32Array(count);
  for (let i = 0; i < count; ++i) {
    const c = (i * 7) % count;
    coordinates.set([(c % Side) * Step, Math.floor(c / Side) * Step, 0], i * 3);
    rotations.set([0, 0, Math.sin(c), Math.cos(c)], i * 4);
    targets[i] = c % 2;
  }
  return Particle.create({
    label: 'sheet',
    coordinates,
    rotations: rotations as never,
    targets,
    entities: targets,
    entityInfo: new Map([0, 1].map((k) => [k, { name: `${k}` }])),
    targetMapping: new Map([0, 1].map((k) => [k, createMolecule(k, spheres)])),
  } as never);
}

/** a wall of spheres that hides the sheet from below */
function createWall(): ParticleList {
  const n = 90;
  const positions = Float32Array.from({ length: n * n * 3 }, (_, v) => {
    const i = Math.floor(v / 3);
    return [((i % n) - (n - 1) / 2) * 2.5, (Math.floor(i / n) - (n - 1) / 2) * 2.5, 0][v % 3];
  });
  const wall = {
    kind: 'sites',
    sites: { count: n * n, positions, radii: new Float32Array(n * n).fill(4) },
    center: Vec3.create(0, 0, 0),
  } as ParticleTarget;
  return Particle.create({
    label: 'wall',
    coordinates: Float32Array.from([Center[0], Center[1], -30]),
    targets: Int32Array.of(0),
    targetMapping: new Map([[0, wall]]),
  } as never);
}

/** the sheet as a slot list: two pages with free slots between them */
function createSlots(sheet: ParticleList) {
  const half = sheet.count / 2;
  const page = (k: number) =>
    Particle.subset(
      sheet,
      Int32Array.from({ length: half }, (_, i) => k * half + i),
    );
  return ParticleSlots.create(sheet, 64, [
    { start: 0, list: page(0) },
    { start: 32, list: page(1) },
  ]);
}

/** two copies of the sheet, the second turned, and a molecule by itself */
function createNested(sheet: ParticleList) {
  return Particle.create({
    label: 'nested',
    coordinates: Float32Array.of(0, 0, 0, 260, 0, 0, 130, 130, 0),
    rotations: Float32Array.of(0, 0, 0, 1, 0, 0, Math.SQRT1_2, Math.SQRT1_2, 0, 0, 0, 1) as never,
    targets: Int32Array.of(0, 0, 1),
    targetMapping: new Map<number, ParticleTarget>([
      [0, { kind: 'particles', particles: sheet, center: Vec3.clone(Center) }],
      [1, createMolecule(0, 6)],
    ]),
  } as never);
}

const PixelCut = {
  variant: 'pixel',
  objects: [
    {
      type: 'plane',
      invert: false,
      position: Vec3.create(Center[0], Center[1], 3),
      rotation: { axis: Vec3.create(1, 0, 0), angle: 90 },
      scale: Vec3.create(1, 1, 1),
      transform: Mat4.identity(),
    },
  ],
};

const Medium = { timeout: 120_000, tags: ['medium'] };

describe.skipIf(!WebGPU.module)('a page store against the list off it on WebGPU', () => {
  let plugin: Awaited<ReturnType<typeof createWebGPUPlugin>>;
  /** the canvas's */
  let renderer: Renderer;
  beforeAll(async () => {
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
    const create = vi.spyOn(Renderer, 'create');
    plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
    await plugin.init();
    renderer = create.mock.results[0].value as Renderer;
    create.mockRestore();
    const canvas = plugin.canvas3d!;
    canvas.setProps({ camera: { ...canvas.props.camera, manualReset: true } });
  });
  afterAll(() => plugin?.dispose());

  const sheet = createSheet();
  const some = [1, 4, 6, 9, 11, 14];

  interface Options {
    list?: ParticleList;
    pageStore: 'auto' | 'on';
    type: string;
    props?: object;
    structure?: object;
    /** levels of detail, as by default; else none */
    levels?: boolean;
    /** the particles overpainted green */
    overpaint?: readonly number[];
    /** the list they are of, `list` by default */
    lociList?: ParticleList;
    color?: 'particle-entity' | 'particle-index';
    transform?: Mat4;
    /** what the view is about, and how far around it */
    target?: Vec3;
    radius?: number;
  }
  type Repr = ReturnType<typeof ParticleTargetRepresentationProvider.factory>;

  async function withRepr<T>(o: Options, f: (repr: Repr) => Promise<T>) {
    const canvas = plugin.canvas3d!;
    const graphics = canvas.graphics as WebGPUContext;
    const list = o.list ?? sheet;
    const themes = {
      colorThemeRegistry: ColorTheme.createRegistry(),
      sizeThemeRegistry: SizeTheme.createRegistry(),
    };
    const provider = ParticleTargetRepresentationProvider;
    const repr = provider.factory({ graphics, ...themes } as never, provider.getParams);
    try {
      const name = o.color ?? 'particle-index';
      themes.colorThemeRegistry.add(BuiltInColorThemes[name] as never);
      const ctx = { particles: list } as never;
      const params = PD.getDefaultValues(themes.colorThemeRegistry.get(name).getParams(ctx));
      repr.setTheme({ ...repr.theme, color: themes.colorThemeRegistry.create(name, ctx, params) });
      const props = PD.getDefaultValues(provider.getParams(themes as never, list));
      await repr
        .createOrUpdate(
          {
            ...props,
            ...(o.levels ? {} : { lodPixelSize: 0 }),
            ...o.props,
            pageStore: o.pageStore,
            structure: { ...props.structure, type: o.type, ...(o.levels ? {} : { lodTolerance: 0 }), ...o.structure },
          } as never,
          list,
        )
        .run();
      const state: { transform?: Mat4; overpaint?: object } = {};
      if (o.transform) state.transform = o.transform;
      if (o.overpaint) {
        const loci = Particle.Loci(o.lociList ?? list, OrderedSet.ofSortedArray(o.overpaint as never));
        state.overpaint = { kind: 'particle-loci', layers: [{ loci, color: Color(0x00ff00), clear: false }] };
      }
      repr.setState(state as never);
      canvas.add(repr);
      canvas.commit(true);
      canvas.camera.setState(canvas.camera.getFocus(o.target ?? Center, o.radius ?? 90), 0);
      return await f(repr);
    } finally {
      canvas.remove(repr);
      canvas.commit(true);
      repr.destroy();
    }
  }
  const onStore = (repr: Repr) => repr.renderObjects.every((r) => isMergedRenderObject(r) && !!r.merged.source?.paged);

  async function draw(o: Options) {
    return withRepr(o, async (repr) => {
      const canvas = plugin.canvas3d!;
      await canvas.whenLevelsMade();
      await drawSettled(canvas, 5);
      const data = new Uint8Array((await (canvas.graphics as WebGPUContext).readDrawingBuffer()).data);
      return { data, onStore: onStore(repr) };
    });
  }
  function countDiffering(a: Uint8Array, b: Uint8Array) {
    let n = 0;
    for (let i = 0; i < a.length; i += 4) {
      if (Math.max(...[0, 1, 2].map((c) => Math.abs(a[i + c] - b[i + c]))) > 16) n += 1;
    }
    return n;
  }
  /** `o` drawn the same on the store as off it, and otherwise than `than` (what it shows is seen) */
  async function expectSame(o: Omit<Options, 'pageStore'>, than: Partial<Options>, seen = 100) {
    const off = await draw({ ...o, pageStore: 'auto' });
    const on = await draw({ ...o, pageStore: 'on' });
    const without = await draw({ ...o, ...than, pageStore: 'on' });
    expect([off.onStore, on.onStore]).toEqual([false, true]);
    expect(countDiffering(on.data, without.data)).toBeGreaterThan(seen);
    // spheres and surfaces overlapping at one depth: a few pixels either way
    expect(countDiffering(off.data, on.data)).toBeLessThan(40);
  }

  it('draws the layers of a loci: an overpaint of some spheres', async () => {
    await expectSame({ type: 'spacefill', overpaint: some }, { overpaint: undefined });
  });

  it('draws the layers of a loci of a list written with tiles', Medium, async () => {
    const list = ParticleTiles.orderByTiles(sheet, 2).list;
    // spheres of a tiled list are the store's by default
    const layered = await draw({ list, type: 'spacefill', overpaint: some, pageStore: 'auto' });
    const off = await draw({
      type: 'spacefill',
      // the same particles by their index in the list ordered
      overpaint: some.map((i) => ParticleTiles.orderByTiles(sheet, 2).order[i]).sort((a, b) => a - b),
      color: 'particle-entity',
      pageStore: 'auto',
    });
    const entity = await draw({
      list,
      type: 'spacefill',
      overpaint: some,
      color: 'particle-entity',
      pageStore: 'auto',
    });
    expect(layered.onStore && entity.onStore).toBe(true);
    expect(off.onStore).toBe(false);
    expect(countDiffering(off.data, entity.data)).toBeLessThan(40);
  });

  it.each(['cartoon', 'gaussian-surface', 'molecular-surface', 'blob-surface'])(
    'draws a cut %s, a surface capped',
    Medium,
    async (type) => {
      const o = { type, props: { clip: PixelCut } };
      await expectSame(o, { props: undefined });
      if (type !== 'cartoon') await expectSame(o, { structure: { solidInterior: false } }, 20);
    },
  );

  it('caps a surface the near plane cuts', Medium, async () => {
    await expectSame(
      { type: 'gaussian-surface', target: Vec3.create(Step, Step, 0), radius: 5 },
      { structure: { solidInterior: false } },
    );
  });

  /** the exported faces: a face its material and its corners to 0.1 Å, sorted */
  async function exportFaces(
    o: Options,
    before?: (repr: Repr) => unknown,
    more?: { others: () => Repr['renderObjects']; onObject: (index: number) => void },
  ) {
    return withRepr(o, async (repr) => {
      const graphics = plugin.canvas3d!.graphics;
      const exporter = new ObjExporter('t', Box3D.create(Vec3(), Vec3()));
      exporter.options.primitivesQuality = 'low';
      await before?.(repr);
      await Task.create('export', async (ctx) => {
        await exporter.addAll([...repr.renderObjects, ...(more?.others() ?? [])], graphics, ctx, more?.onObject);
      }).run();
      const { obj } = await exporter.getData();
      const vertices: string[] = [];
      const faces: string[] = [];
      let material = '';
      for (const line of obj.split('\n')) {
        const [kind, ...rest] = line.split(' ');
        if (kind === 'v') vertices.push(rest.map((x) => (Math.round(+x * 10) / 10 || 0).toFixed(1)).join(','));
        else if (kind === 'usemtl') material = rest[0];
        else if (kind === 'f') {
          const corners = rest.map((x) => vertices[+x.split('//')[0] - 1]).sort();
          faces.push(`${material} ${corners.join(' ')}`);
        }
      }
      return { faces: faces.sort(), onStore: onStore(repr) };
    });
  }
  /** all but a few faces the same (a corner's coordinate rounded the other way) */
  function expectSameFaces(a: string[], b: string[]) {
    expect(a.length).toBeGreaterThan(1000);
    expect(b.length).toBe(a.length);
    const left = new Map<string, number>();
    for (const f of a) left.set(f, (left.get(f) ?? 0) + 1);
    let other = 0;
    for (const f of b) {
      const n = left.get(f) ?? 0;
      if (n > 0) left.set(f, n - 1);
      else other += 1;
    }
    expect(other).toBeLessThan(a.length * 0.02);
  }

  // few spheres a molecule: each many faces as exported
  const small = createSheet(6);
  // each with the same copies as a flat list, off the store: slot lists and lists with templates are the store's
  // whatever `pageStore` is
  const lists: [string, () => { list: ParticleList; flat: ParticleList }][] = [
    ['a list', () => ({ list: small, flat: small })],
    ['a slot list', () => ({ list: createSlots(small), flat: small })],
    [
      'a list with templates',
      () => {
        const list = createNested(small);
        return { list, flat: ParticleNesting.flatten(list) };
      },
    ],
  ];
  const quality = { quality: 'lowest' };
  const placed = Mat4.fromTranslation(Mat4(), Vec3.create(30, -20, 10));

  it.each(lists)('exports %s: spheres placed, colored and overpainted', Medium, async (name, create) => {
    const { list, flat } = create();
    const nested = name === 'a list with templates';
    const o = { type: 'spacefill', color: 'particle-entity', transform: placed, structure: quality } as const;
    // of the list with templates a copy and the molecule
    const copy = Array.from({ length: small.count + 1 }, (_, i) => small.count + i);
    const off = await exportFaces({ ...o, list: flat, overpaint: nested ? copy : [1, 4], pageStore: 'auto' });
    const on = await exportFaces({ ...o, list, overpaint: nested ? [1, 2] : [1, 4], pageStore: 'on' });
    expect([off.onStore, on.onStore]).toEqual([false, true]);
    expectSameFaces(off.faces, on.faces);
  });

  it.each(['cartoon', 'gaussian-surface'])('exports a list: a %s', Medium, async (type) => {
    const o = { type, overpaint: some };
    const off = await exportFaces({ ...o, pageStore: 'auto' });
    const on = await exportFaces({ ...o, pageStore: 'on' });
    expect([off.onStore, on.onStore]).toEqual([false, true]);
    expectSameFaces(off.faces, on.faces);
  });

  it('exports the finest surfaces made of a list drawn in levels', Medium, async () => {
    const o = { type: 'gaussian-surface', levels: true, radius: 40 } as const;
    const settle = async () => {
      await plugin.canvas3d!.whenLevelsMade();
      await drawSettled(plugin.canvas3d!, 5);
    };
    const off = await exportFaces({ ...o, pageStore: 'auto' }, settle);
    const on = await exportFaces({ ...o, pageStore: 'on' }, settle);
    expect([off.onStore, on.onStore]).toEqual([false, true]);
    expectSameFaces(off.faces, on.faces);
  });

  it('exports every surface though one is let go meanwhile', Medium, async () => {
    const o = { type: 'gaussian-surface', pageStore: 'on' } as const;
    const all = await exportFaces(o);
    const read = ArenaSurface.prototype.read;
    let letGo = 0;
    const spy = vi.spyOn(ArenaSurface.prototype, 'read');
    const some = await exportFaces(o, (repr) => {
      const surfaces = repr.renderObjects.flatMap((r) =>
        isMergedRenderObject(r) ? getMergedMembers(r).map((m) => ArenaSurface.fromValues(m.values as never)!) : [],
      );
      // as the first is read, all of them
      spy.mockImplementation(function (this: ArenaSurface, ...args) {
        if (letGo === 0) for (const s of surfaces) s.destroy();
        letGo += 1;
        return read.apply(this, args);
      });
    }).finally(() => spy.mockRestore());
    expect(letGo).toBe(2);
    expectSameFaces(all.faces, some.faces);
  });

  it.each(['on', 'auto'] as const)(
    'exports a list as it was though it is gone while another is written (pageStore %s)',
    Medium,
    async (pageStore) => {
      const o = { type: 'gaussian-surface', pageStore, levels: true, radius: 40 } as const;
      const settle = async () => {
        await plugin.canvas3d!.whenLevelsMade();
        await drawSettled(plugin.canvas3d!, 5);
      };
      const exportTwo = (goes: boolean) =>
        withRepr(o, (second) =>
          exportFaces(o, settle, {
            others: () => second.renderObjects,
            onObject: (i) => {
              if (goes && i === 0) second.destroy();
            },
          }),
        );
      const all = await exportTwo(false);
      const some = await exportTwo(true);
      expectSameFaces(all.faces, some.faces);
    },
  );

  it('caps the copies the second phase of a cull finds', Medium, async () => {
    const canvas = plugin.canvas3d!;
    const graphics = canvas.graphics as WebGPUContext;
    const { hiZ, camera, multiSample, postprocessing } = canvas.props;
    const snapshot = canvas.camera.getSnapshot();
    canvas.setProps({
      camera: { ...camera, mode: 'perspective' },
      multiSample: { ...multiSample, mode: 'off' },
      postprocessing: {
        ...postprocessing,
        occlusion: { name: 'off', params: {} },
        outline: { name: 'off', params: {} },
      },
      hiZ: { ...hiZ, enabled: false, gpu: true, twoPhase: true },
    });
    let time = now();
    const tick = async () => {
      canvas.commit(true);
      canvas.requestDraw();
      canvas.tick((time += 100) as now.Timestamp, { isSynchronous: true });
      await graphics.resources.pending.whenReady();
      return new Uint8Array((await graphics.readDrawingBuffer()).data);
    };
    const look = (up: Vec3, direction: Vec3) =>
      canvas.camera.setState(
        {
          target: Center,
          position: Vec3.scaleAndAdd(Vec3(), Center, direction, 140),
          up,
          radius: 110,
          radiusMax: 110,
        },
        0,
      );
    const wall = {
      list: createWall(),
      type: 'spacefill',
      pageStore: 'on',
      structure: { sizeFactor: 4 },
    } as const;
    /** from below, the copies hidden by the wall, then a jump to above: those found by the second phase */
    const jump = (structure: object, before?: () => unknown) =>
      withRepr({ type: 'gaussian-surface', pageStore: 'on', props: { clip: PixelCut }, structure }, async () => {
        look(Vec3.create(0, 1, 0), Vec3.create(0, 0, -1));
        for (let i = 0; i < 12; ++i) await tick();
        look(Vec3.create(0, 1, 0), Vec3.create(0, 0, 1));
        before?.();
        const first = await tick();
        for (let i = 0; i < 6; ++i) await tick();
        return { first, settled: await tick() };
      });
    try {
      const { capped, open, firstPhase } = await withRepr(wall, async () => ({
        capped: await jump({}),
        open: await jump({ solidInterior: false }),
        firstPhase: await jump({}, () => vi.spyOn(renderer, 'renderOpaqueSecond').mockImplementationOnce(() => {})),
      }));
      // the copies hidden before the jump are drawn by the second phase
      expect(countDiffering(firstPhase.first, capped.first)).toBeGreaterThan(200);
      expect(countDiffering(capped.settled, open.settled)).toBeGreaterThan(20);
      expect(countDiffering(capped.first, capped.settled)).toBeLessThan(5);
    } finally {
      vi.restoreAllMocks();
      canvas.setProps({ hiZ, camera, multiSample, postprocessing });
      canvas.camera.setState(snapshot, 0);
    }
  });

  /** the members' colors, a copy each */
  const colorsOf = (repr: Repr) =>
    repr.renderObjects.flatMap((r) =>
      isMergedRenderObject(r)
        ? getMergedMembers(r).map((m) => {
            const { array } = m.values.tColor.ref.value;
            const n = m.values.instanceCount.ref.value;
            return Array.from({ length: n }, (_, i) => array.slice(i * 4, i * 4 + 3).join());
          })
        : [],
    );

  it('gives the copies of a template the colors they are drawn with, by index too', async () => {
    const list = createNested(small);
    await withRepr({ list, type: 'spacefill', color: 'particle-index', pageStore: 'on' }, async (repr) => {
      // per target of the sheet both copies' eight particles: the same colors, of different particles others
      const sheets = colorsOf(repr).filter((c) => c.length === small.count);
      expect(sheets.length).toBe(2);
      for (const c of sheets) {
        expect(c.slice(8)).toEqual(c.slice(0, 8));
        expect(new Set(c).size).toBeGreaterThan(3);
      }
    });
  });

  it('leaves out the layers of a loci of another list, as drawn', async () => {
    const o = { type: 'spacefill', overpaint: some, pageStore: 'on' } as const;
    const overpainted = (repr: Repr) =>
      repr.renderObjects.flatMap((r) =>
        isMergedRenderObject(r) ? getMergedMembers(r).map((m) => m.values.dOverpaint.ref.value) : [],
      );
    expect(await withRepr(o, async (repr) => overpainted(repr))).toContain(true);
    expect(await withRepr({ ...o, lociList: small }, async (repr) => overpainted(repr))).not.toContain(true);
  });

  it('gives the finest surfaces made, another as finer ones are', Medium, async () => {
    const o = {
      type: 'gaussian-surface',
      pageStore: 'on',
      levels: true,
      radius: 40,
    } as const;
    await withRepr(o, async (repr) => {
      // a surface's page table: another surface's another
      const tables = () =>
        repr.renderObjects.flatMap((r) =>
          isMergedRenderObject(r)
            ? getMergedMembers(r).map((m) => (m.values as { uIsoTableBase: ValueCell<number> }).uIsoTableBase.ref.value)
            : [],
        );
      // held, as the bounding sphere helper does
      const held = repr.renderObjects.map((r) => isMergedRenderObject(r) && getMergedMembers(r));
      const before = tables();
      expect(tables()).toEqual(before);
      await plugin.canvas3d!.whenLevelsMade();
      const after = tables();
      expect(after.length).toBe(2);
      for (const t of after) expect(before).not.toContain(t);
      expect(held.length).toBe(repr.renderObjects.length);
    });
  });

  it('gives its copies one by one, the same till it changes', async () => {
    await withRepr({ type: 'spacefill', pageStore: 'on' }, async (repr) => {
      const [object] = repr.renderObjects;
      if (!isMergedRenderObject(object)) throw new Error('not merged');
      const members = getMergedMembers(object);
      expect(members.map((m) => m.values.instanceCount.ref.value)).toEqual([8, 8]);
      // within the object's bounds
      const s = object.values.boundingSphere.ref.value;
      for (const m of members) {
        const b = m.values.boundingSphere.ref.value;
        expect(Vec3.distance(b.center, s.center) + b.radius).toBeLessThan(s.radius * 1.5);
      }
      expect(getMergedMembers(object)).toBe(members);
      repr.setState({ transform: placed });
      const moved = getMergedMembers(object);
      expect(moved).not.toBe(members);
      const [a, b] = [members[0], moved[0]].map((m) => m.values.boundingSphere.ref.value.center);
      expect(Vec3.distance(a, b)).toBeCloseTo(Vec3.magnitude(Vec3.create(30, -20, 10)), 3);
    });
  });

  it('shows its copies in the bounding sphere helper, written out where shown alone', async () => {
    await withRepr({ type: 'spacefill', pageStore: 'on' }, async (repr) => {
      const { graphics, scene } = plugin.canvas3d as unknown as { graphics: WebGPUContext; scene: Scene };
      const parent = scene ?? Scene.create(graphics);
      if (!scene) {
        for (const o of repr.renderObjects) parent.add(o);
        parent.commit();
      }
      const helper = new BoundingSphereHelper(graphics, parent, { objectBoundingSpheres: true });
      helper.update();
      // the scene's two and the object's
      expect(helper.scene.renderables.length).toBe(3);
      helper.setProps({ instanceBoundingSpheres: true });
      helper.syncVisibility();
      const instances: number[] = [];
      helper.scene.forEach((_, o) => {
        if (o.state.visible) instances.push(o.values.instanceCount.ref.value);
      });
      // the object's and its two targets', a sphere a copy
      expect(instances.sort((a, b) => a - b)).toEqual([1, 8, 8]);
      // read again by an update alone: in a frame those shown, hidden with their object
      const reads = repr.renderObjects.map((o) => {
        if (!isMergedRenderObject(o)) throw new Error('not merged');
        return vi.spyOn(o.merged.source!, 'getMembers' as never);
      });
      repr.setState({ transform: placed, visible: false });
      helper.syncVisibility();
      let shown = 0;
      helper.scene.forEach((_, o) => (shown += o.state.visible ? 1 : 0));
      expect(shown).toBe(0);
      for (const r of reads) expect(r).not.toHaveBeenCalled();
      // too many copies to write out: told, not thrown
      const warn = vi.spyOn(console, 'warn').mockImplementation(() => {});
      const failing = new BoundingSphereHelper(graphics, parent, { instanceBoundingSpheres: true });
      for (const r of reads) {
        r.mockImplementation((() => {
          throw new Error('too many');
        }) as never);
      }
      failing.update();
      failing.update();
      expect(warn).toHaveBeenCalledTimes(1);
      for (const r of reads) r.mockRestore();
      warn.mockRestore();
      failing.clear();
      helper.clear();
      if (!scene) parent.clear();
    });
  });
});
