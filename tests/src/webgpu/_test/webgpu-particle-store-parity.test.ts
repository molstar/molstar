/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { Box3D } from '@molstar/core/math/geometry';
import { Mat4, Quat, Vec3 } from '@molstar/core/math/linear-algebra';
import { Task } from '@molstar/core/task';
import { now } from '@molstar/core/util/now';
import type { ValueCell } from '@molstar/core/util/value-cell';
import { BoundingSphereHelper } from '@molstar/debug-helpers-extension/bounding-sphere-helper';
import { ObjExporter } from '@molstar/geo-export-extension/obj-exporter';
import { ArenaSurface } from '@molstar/graphics/geo/geometry/arena-surface';
import { Renderer } from '@molstar/graphics/gl/renderer';
import { Scene } from '@molstar/graphics/gl/scene';
import type { WebGPUContext } from '@molstar/graphics/gl/webgpu/context';
import { getMergedMembers, isMergedRenderObject } from '@molstar/graphics/gl/render-object';
import { getTargetBoundarySphere } from '@molstar/graphics/repr/particles/representation/target/values';
import { Particle, type ParticleList, type ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { ParticleNesting } from '@molstar/model/model/particles/particle-nesting';
import { ParticleSlots } from '@molstar/model/model/particles/particle-slots';
import { ParticleTiles } from '@molstar/model/model/particles/particle-tiles';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { drawSettled } from '@molstar/engine-headless/testing/level-change';
import { drawSettledView } from '@molstar/engine-headless/testing/settled-view';
import {
  countDiffering,
  createMolecule,
  createNested,
  createSheet,
  getSheetCenter,
  isOnStore,
  readImage,
  SheetStep,
  stubImageData,
  type TargetRepr,
  type TargetReprOptions,
  withTargetRepr,
} from '@molstar/engine-headless/testing/target-sheet';
import { WebGPU } from '@molstar/engine-headless/testing/webgpu-module';
import { createWebGPUPlugin } from '@molstar/engine-headless/testing/webgpu-plugin';

// What a page store's list shares with one off it beyond its plain picture (particle-store.md §5): the layers of a loci,
// the caps of cut surfaces, its copies as the geometry export and the debug helpers read them.

const Size = 200;
const Center = getSheetCenter(4);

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

/** surfaces quick to make, where how fine they are is not what is told */
const Coarse = { quality: 'low' };

describe.skipIf(!WebGPU.module)('a page store against the list off it on WebGPU', () => {
  let plugin: Awaited<ReturnType<typeof createWebGPUPlugin>>;
  /** the canvas's */
  let renderer: Renderer;
  beforeAll(async () => {
    stubImageData();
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

  type Options = Omit<TargetReprOptions, 'list' | 'target'> & Partial<TargetReprOptions>;
  const withRepr = <T>(o: Options, f: (repr: TargetRepr) => Promise<T>) =>
    withTargetRepr(plugin.canvas3d!, { list: sheet, target: Center, ...o }, f);
  const onStore = isOnStore;

  async function draw(o: Options) {
    return withRepr(o, async (repr) => {
      const canvas = plugin.canvas3d!;
      await drawSettledView(canvas);
      return { data: await readImage(canvas), onStore: onStore(repr) };
    });
  }
  /** the hues of the pixels drawn (levels tinted), those of a few pixels left out */
  function getTints(data: Uint8Array) {
    const counts = new Map<number, number>();
    for (let i = 0; i < data.length; i += 4) {
      const [r, g, b] = [data[i], data[i + 1], data[i + 2]];
      const max = Math.max(r, g, b);
      const range = max - Math.min(r, g, b);
      if (range < 60) continue;
      const h = max === r ? (g - b) / range : max === g ? 2 + (b - r) / range : 4 + (r - g) / range;
      const hue = Math.round(((h + 6) % 6) * 2) % 12;
      counts.set(hue, (counts.get(hue) ?? 0) + 1);
    }
    return [...counts].filter(([, n]) => n > 20).length;
  }
  /** `o` drawn the same on the store as off it, and otherwise than `than` (what it shows is seen) */
  async function expectSame(o: Omit<Options, 'pageStore'>, than: Partial<Options>, seen = 100) {
    const off = await draw({ ...o, pageStore: 'auto' });
    const on = await draw({ ...o, pageStore: 'on' });
    const structure = { ...o.structure, ...than.structure };
    const without = await draw({ ...o, ...than, structure, pageStore: 'on' });
    expect([off.onStore, on.onStore]).toEqual([false, true]);
    expect(countDiffering(on.data, without.data)).toBeGreaterThan(seen);
    // spheres and surfaces overlapping at one depth: a few pixels either way
    expect(countDiffering(off.data, on.data)).toBeLessThan(40);
  }

  it('changes the level of its copies at once where the spread is set off, the camera still', {
    tags: ['medium'],
  }, async () => {
    const canvas = plugin.canvas3d!;
    const setRenderer = (props: object) => canvas.setProps({ renderer: { ...canvas.props.renderer, ...props } });
    const image = async () => {
      await canvas.whenLevelsMade();
      await drawSettled(canvas, 5);
      return new Uint8Array((await (canvas.graphics as WebGPUContext).readDrawingBuffer()).data);
    };
    const { mode } = canvas.props.camera;
    // of one size on screen everywhere in an orthographic view: no distance to spread
    canvas.setProps({ camera: { ...canvas.props.camera, mode: 'perspective' } });
    // each draw tinted by its level
    setRenderer({ debugLevels: true });
    const list = createSheet(3000);
    try {
      const drawn = [];
      for (const pageStore of ['auto', 'on'] as const) {
        const o = { list, type: 'spacefill', levels: true, pageStore, radius: 170 };
        drawn.push(
          await withRepr(o, async (repr) => {
            expect(onStore(repr)).toBe(pageStore === 'on');
            const spread = await image();
            setRenderer({ levelSpread: 0 });
            const still = await image();
            // as a view culled anew
            const state = canvas.camera.getSnapshot();
            canvas.camera.setState({ ...state, radius: state.radius * 1.5 }, 0);
            await image();
            canvas.camera.setState(state, 0);
            const again = await image();
            setRenderer({ levelSpread: 0.5 });
            return { spread, still, again };
          }),
        );
      }
      for (const { spread, still, again } of drawn) {
        expect(countDiffering(spread, still)).toBeGreaterThan(30);
        expect(countDiffering(still, again)).toBe(0);
        // one level
        expect(getTints(still)).toBe(1);
        expect(getTints(spread)).toBe(2);
      }
    } finally {
      setRenderer({ debugLevels: false, levelSpread: 0.5 });
      canvas.setProps({ camera: { ...canvas.props.camera, mode } });
    }
  });

  it('changes the level of a copy placed far off its middle at the same distance', Medium, async () => {
    const canvas = plugin.canvas3d!;
    const setRenderer = (props: object) => canvas.setProps({ renderer: { ...canvas.props.renderer, ...props } });
    const { mode } = canvas.props.camera;
    canvas.setProps({ camera: { ...canvas.props.camera, mode: 'perspective' } });
    setRenderer({ debugLevels: true, levelSpread: 0 });
    // each copy its middle 30 Å to another side of its particle, toward the view and away from it too
    const list = createSheet();
    const rotations = new Float32Array(list.count * 4);
    for (let i = 0; i < list.count; ++i) rotations.set([0, Math.sin(i * 0.7), 0, Math.cos(i * 0.7)], i * 4);
    const targets = new Map([0, 1].map((k) => [k, { ...createMolecule(k), center: Vec3.create(30, 0, 0) }]));
    const turned = Particle.create({ ...list, rotations, targets: list.targets, targetMapping: targets } as never);
    try {
      const drawn = [];
      for (const pageStore of ['auto', 'on'] as const) {
        const o = { list: turned, type: 'cartoon', levels: true, pageStore };
        drawn.push(
          await withRepr(o, async (repr) => {
            expect(onStore(repr)).toBe(pageStore === 'on');
            const images = [];
            for (let radius = 100; radius < 1000; radius *= 1.12) {
              canvas.camera.setState(canvas.camera.getFocus(Center, radius), 0);
              await canvas.whenLevelsMade();
              await drawSettled(canvas, 5);
              images.push(new Uint8Array((await (canvas.graphics as WebGPUContext).readDrawingBuffer()).data));
            }
            return images;
          }),
        );
      }
      const [off, on] = drawn;
      // drawn at more than one level over the distances
      expect(getTints(Uint8Array.from(off.flatMap((d) => [...d])))).toBeGreaterThan(1);
      for (let i = 0; i < off.length; ++i) expect(countDiffering(off[i], on[i])).toBeLessThan(20);
    } finally {
      setRenderer({ debugLevels: false, levelSpread: 0.5 });
      canvas.setProps({ camera: { ...canvas.props.camera, mode } });
    }
  });

  it.each([
    ['spacefill', false],
    ['cartoon', false],
    ['spacefill', true],
  ] as const)(
    'changes the level of a copy whatever point of it places it: %s, of a template: %s',
    Medium,
    async (type, nested) => {
      const canvas = plugin.canvas3d!;
      const setRenderer = (props: object) => canvas.setProps({ renderer: { ...canvas.props.renderer, ...props } });
      const { mode } = canvas.props.camera;
      canvas.setProps({ camera: { ...canvas.props.camera, mode: 'perspective' } });
      setRenderer({ debugLevels: true, levelSpread: 0 });
      // the same copies placed by their spheres' centers and by points 30 Å off them
      const rotations = new Float32Array(sheet.count * 4);
      for (let i = 0; i < sheet.count; ++i) rotations.set([0, Math.sin(i * 0.7), 0, Math.cos(i * 0.7)], i * 4);
      const place = (offset: number) => {
        const list = createSheet(3000);
        const coordinates = Float32Array.from(list.coordinates);
        const targets = [0, 1].map((k) => createMolecule(k, 3000));
        const targetMapping = new Map(
          targets.map((t, k) => {
            const center = Vec3.clone(getTargetBoundarySphere(t)!.center);
            center[0] += offset;
            return [k, { ...t, center }];
          }),
        );
        for (let i = 0; i < list.count; ++i) {
          const by = Vec3.create(offset, 0, 0);
          Vec3.transformQuat(by, by, Quat.fromArray(Quat(), rotations, i * 4));
          for (let a = 0; a < 3; ++a) coordinates[i * 3 + a] += by[a];
        }
        const placed = Particle.create({ ...list, coordinates, rotations, targetMapping } as never);
        return nested ? createNested(placed) : placed;
      };
      try {
        const drawn = [];
        for (const offset of [0, 30]) {
          const o = { list: place(offset), type, levels: true, pageStore: 'on' as const };
          drawn.push(
            await withRepr(o, async (repr) => {
              expect(onStore(repr)).toBe(true);
              const images = [];
              for (let radius = 120; radius < 420; radius *= 1.06) {
                canvas.camera.setState(canvas.camera.getFocus(Center, radius), 0);
                await drawSettledView(canvas);
                images.push(new Uint8Array((await (canvas.graphics as WebGPUContext).readDrawingBuffer()).data));
              }
              return images;
            }),
          );
        }
        const [middle, off] = drawn;
        expect(getTints(Uint8Array.from(middle.flatMap((d) => [...d])))).toBeGreaterThan(1);
        for (let i = 0; i < off.length; ++i) expect(countDiffering(middle[i], off[i])).toBeLessThan(20);
      } finally {
        setRenderer({ debugLevels: false, levelSpread: 0.5 });
        canvas.setProps({ camera: { ...canvas.props.camera, mode } });
      }
    },
  );

  it.each(['spacefill', 'cartoon', 'gaussian-surface'])(
    'draws the sides of each copy by the quality of its target: %s',
    Medium,
    async (type) => {
      // a small target and one of many atoms, of a lower quality
      const small = createMolecule(0);
      const large = createMolecule(1, 100_001);
      const targetMapping = new Map([small, large].map((t, k) => [k, t]));
      const list = Particle.create({ ...createSheet(), targetMapping } as never);
      for (const pageStore of ['auto', 'on'] as const) {
        const sides = await withRepr({ list, type, pageStore }, async (repr) => {
          expect(onStore(repr)).toBe(pageStore === 'on');
          await plugin.canvas3d!.whenLevelsMade();
          return repr.renderObjects.map(
            (r) => (r.values as { uDoubleSided: ValueCell<boolean> }).uDoubleSided.ref.value,
          );
        });
        expect(sides.sort(), pageStore).toEqual([false, true]);
      }
      // cut open, by pixel: the insides of the one seen, not of the other (of spheres their caps are)
      if (type === 'cartoon')
        await expectSame({ list, type, props: { clip: PixelCut } }, { structure: { quality: 'highest' } }, 20);
    },
  );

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
      const o = { type, props: { clip: PixelCut }, structure: Coarse };
      await expectSame(o, { props: undefined });
      if (type !== 'cartoon') await expectSame(o, { structure: { solidInterior: false } }, 20);
    },
  );

  it('caps a surface the near plane cuts', Medium, async () => {
    await expectSame(
      { type: 'gaussian-surface', target: Vec3.create(SheetStep, SheetStep, 0), radius: 5, structure: Coarse },
      { structure: { solidInterior: false } },
    );
  });

  it('draws no caps where the near plane cuts no copy but their sphere', Medium, async () => {
    const canvas = plugin.canvas3d!;
    const { calls } = canvas.graphics.stats;
    const drawn = () => calls.indirect + calls.replayedIndirect;
    const snapshot = canvas.camera.getSnapshot();
    /** the draws of a frame at rest, the near plane `front` before the sheet, all of it in a sphere of about 120 */
    const count = (front: number, solidInterior: boolean) =>
      withRepr({ type: 'gaussian-surface', pageStore: 'on', structure: { solidInterior } }, async (repr) => {
        const position = Vec3.create(Center[0], Center[1], 200);
        canvas.camera.setState({ position, target: Center, radius: front, radiusMax: front }, 0);
        expect(onStore(repr)).toBe(true);
        await canvas.whenLevelsMade();
        await drawSettled(canvas, 5);
        // the least of several frames: until a cull's records are read back, at no set frame, the empty ones are drawn
        // too
        let least = Infinity;
        for (let i = 0; i < 8; ++i) {
          const before = drawn();
          await drawSettled(canvas, 1);
          least = Math.min(least, drawn() - before);
        }
        expect(least).toBeGreaterThan(0);
        return least;
      });
    try {
      expect(await count(60, true)).toBe(await count(60, false));
      expect(await count(5, true)).toBeGreaterThan(await count(5, false));
    } finally {
      canvas.camera.setState(snapshot, 0);
    }
  });

  it('caps by the near plane as the camera has it, the levels frozen or not', Medium, async () => {
    const canvas = plugin.canvas3d!;
    const { calls } = canvas.graphics.stats;
    const snapshot = canvas.camera.getSnapshot();
    const freeze = (freezeLevels: boolean) => canvas.setProps({ renderer: { ...canvas.props.renderer, freezeLevels } });
    const look = (z: number) => {
      const position = Vec3.create(Center[0], Center[1], z);
      canvas.camera.setState({ position, target: Center, radius: 5, radiusMax: 5 }, 0);
    };
    const count = (solidInterior: boolean) =>
      withRepr({ type: 'gaussian-surface', pageStore: 'on', structure: { solidInterior } }, async () => {
        await canvas.whenLevelsMade();
        look(260);
        await drawSettled(canvas, 3);
        freeze(true);
        look(200);
        await drawSettled(canvas, 5);
        const before = calls.indirect + calls.replayedIndirect;
        await drawSettled(canvas, 1);
        freeze(false);
        return calls.indirect + calls.replayedIndirect - before;
      });
    try {
      expect(await count(true)).toBeGreaterThan(await count(false));
    } finally {
      freeze(false);
      canvas.camera.setState(snapshot, 0);
    }
  });

  it('caps the copies still drawn while an update moves them away', Medium, async () => {
    const canvas = plugin.canvas3d!;
    const { calls } = canvas.graphics.stats;
    const snapshot = canvas.camera.getSnapshot();
    const list = createSlots(sheet);
    // both pages far behind, some of a target the store has no surface of yet: the update waits for it
    const count = sheet.count;
    const coordinates = Float32Array.from(sheet.coordinates as ArrayLike<number>);
    for (let i = 0; i < count; ++i) coordinates[i * 3 + 2] = -300;
    const away = Particle.create({
      ...sheet,
      coordinates,
      targets: Int32Array.from({ length: count }, (_, i) => i % 3),
      targetMapping: new Map([0, 1, 2].map((k) => [k, createMolecule(k)])),
    } as never);
    const page = (k: number) =>
      Particle.subset(
        away,
        Int32Array.from({ length: count / 2 }, (_, i) => (k * count) / 2 + i),
      );
    const moved = ParticleSlots.update(
      list,
      [
        { start: 0, list: page(0) },
        { start: 32, list: page(1) },
      ],
      [0, 32],
    );
    try {
      await withRepr({ list, type: 'gaussian-surface', pageStore: 'on' }, async (repr) => {
        expect(onStore(repr)).toBe(true);
        await canvas.whenLevelsMade();
        let x = 0;
        let time = now();
        /** the draws of a frame, the camera moved a little each */
        const frame = () => {
          x += 0.01;
          const position = Vec3.create(Center[0] + x, Center[1], 200);
          canvas.camera.setState({ position, target: Center, radius: 5, radiusMax: 5 }, 0);
          const before = calls.indirect + calls.replayedIndirect;
          canvas.requestDraw();
          canvas.tick((time += 100) as now.Timestamp, { isSynchronous: true });
          return calls.indirect + calls.replayedIndirect - before;
        };
        let rest = 0;
        for (let i = 0; i < 6; ++i) {
          rest = frame();
          await drawSettled(canvas, 1);
        }
        let done = false;
        const update = repr
          .createOrUpdate({}, moved)
          .run()
          .then(() => (done = true));
        const during: number[] = [];
        // at each of its steps: the store's pages changed at one, uploaded after the last
        while (!done) {
          during.push(frame());
          await Promise.resolve();
        }
        await update;
        // the copies with their caps till they are gone, the second with the store's pages moved already
        const drawn = during.filter((n) => n > 0);
        expect(drawn.length).toBeGreaterThan(1);
        expect(new Set(drawn)).toEqual(new Set([rest]));
      });
    } finally {
      canvas.camera.setState(snapshot, 0);
    }
  });

  /** the exported faces: a face its material and its corners to 0.1 Å, sorted */
  async function exportFaces(
    o: Options,
    before?: (repr: TargetRepr) => unknown,
    more?: { others: () => TargetRepr['renderObjects']; onObject: (index: number) => void },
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
    const settle = () => drawSettledView(plugin.canvas3d!);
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
      const settle = () => drawSettledView(plugin.canvas3d!);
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
  const colorsOf = (repr: TargetRepr, layer: 'tColor' | 'tCopyColor' = 'tColor') =>
    repr.renderObjects.flatMap((r) =>
      isMergedRenderObject(r)
        ? getMergedMembers(r).map((m) => {
            const { array } = (m.values as unknown as Record<typeof layer, ValueCell<{ array: Uint8Array }>>)[layer].ref
              .value;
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

  it(
    "colors by a level of the list's as by its theme, templates and tiles too, its copies read so",
    Medium,
    async () => {
      const coloring = 'particle-index';
      const structure = {
        colorLevels: [
          { coloring: 'particle-hierarchy', until: 1e3, carbonColor: 'next' },
          { coloring, until: 1e4, carbonColor: 'next' },
        ],
      };
      const lists: [string, ParticleList][] = [
        ['nested', createNested(small)],
        ['tiled', ParticleTiles.orderByTiles(sheet, 2).list],
        ['flat', sheet],
      ];
      for (const [name, list] of lists) {
        const o = { list, type: 'spacefill', pageStore: 'on' } as const;
        const theme = await draw({ ...o, color: coloring });
        const plain = await draw({ ...o, color: 'particle-entity' });
        const level = await draw({ ...o, color: 'particle-entity', structure });
        expect(level.onStore, name).toBe(true);
        expect(countDiffering(theme.data, plain.data), name).toBeGreaterThan(100);
        expect(countDiffering(theme.data, level.data), name).toBe(0);
        const own = await withRepr({ ...o, color: coloring }, async (repr) => colorsOf(repr));
        const read = await withRepr({ ...o, color: 'particle-entity', structure }, async (repr) =>
          colorsOf(repr, 'tCopyColor'),
        );
        expect(read, name).toEqual(own);
      }
    },
  );

  it('leaves out the layers of a loci of another list, as drawn', async () => {
    const o = { type: 'spacefill', overpaint: some, pageStore: 'on' } as const;
    const overpainted = (repr: TargetRepr) =>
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
