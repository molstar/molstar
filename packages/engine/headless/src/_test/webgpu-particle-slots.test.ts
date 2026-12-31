/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { PagedShareCounts } from '@molstar/graphics/gl/renderable/merged-paged-culler';
import { readFileSync } from 'node:fs';
import { Color } from '@molstar/core/util/color';
import type { ValueCell } from '@molstar/core/util/value-cell';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { createStructureSiteTrace } from '@molstar/model/formats/particles/site-trace';
import { Shape } from '@molstar/model/model/shape';
import type { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { MeshBuilder } from '@molstar/graphics/geo/geometry/mesh/mesh-builder';
import { addSphere } from '@molstar/graphics/geo/geometry/mesh/builder/sphere';
import { setMeshLodLevels } from '@molstar/graphics/geo/geometry/mesh/mesh-levels';
import { describe, expect, it, vi } from 'vitest';
import { until } from '@molstar/test-harness/wait';
import { Mat4, Vec2, Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import { Ray3D } from '@molstar/core/math/geometry/primitives/ray3d';
import { cameraProject } from '@molstar/graphics/canvas3d/camera/util';
import { ClipGhostParams } from '@molstar/graphics/canvas3d/passes/clip-ghost';
import { ImagePass } from '@molstar/graphics/canvas3d/passes/image';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { OrderedSet } from '@molstar/core/data/int';
import { CustomProperties } from '@molstar/model/model/custom-property';
import { Particle, type ParticleList, type ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { MarkerAction } from '@molstar/core/util/marker-action';
import type { MergedGraphicsRenderObject } from '@molstar/graphics/gl/render-object';
import type { WebGPUContext } from '@molstar/graphics/gl/webgpu/context';
import { LevelsOnDemandTimes } from '@molstar/graphics/repr/levels-on-demand';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { ParticlesRegistry } from '@molstar/engine/particles-registry';
import { PluginStateTransform, PluginStateObject as SO } from '@molstar/engine/state/objects';
import { ParticlesRepresentation3D } from '@molstar/engine/state/transforms/particles/representation';
import {
  ParticleTileSetFromList,
  ParticleTileSetFromPack,
  ParticleTilesView,
} from '@molstar/engine/state/transforms/particles/tiles';
import { ParticleTileView } from '@molstar/model/model/particles/particle-tile-view';
import { writeParticlePack } from '@molstar/model/formats/particles/pack';
import { Asset } from '@molstar/core/util/assets';

import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';
import { identifyRead } from './settled-view.js';
import { stepClock } from './step-clock.js';

// A slot view of a tile set (`ParticleTilesView`'s `slots`) drawn by the target representation's store-backed object
// (`paged.ts`): the image of the flat view of the same tiles, as tiles are let go and added again; a pick its
// particle, through a canvas multi-sampled over time. Medium: each test a scene of several views and representations,
// seconds.

const readExample = (name: string) => readFileSync(new URL(`../../../../../data/examples/${name}`, import.meta.url));

const Size = 64;
const Count = 64;

/**
 * 64 particles on a 4³ lattice over 0-90 Å, targets 1 and 2 alternating along x (sites each, 6 Å); `shaped`: three
 * sites of 3 Å each, target 1's along x, target 2's along y (an instance drawn as the other target's shows), target 1
 * below z 45 (the tiles 0-3), target 2 above
 */
function createList(shaped = false): ParticleList {
  const coordinates = new Float32Array(Count * 3);
  const targets = new Int32Array(Count);
  for (let i = 0; i < Count; ++i) {
    const x = i % 4;
    coordinates.set([x * 30, (Math.floor(i / 4) % 4) * 30, Math.floor(i / 16) * 30], i * 3);
    targets[i] = shaped ? (Math.floor(i / 16) < 2 ? 1 : 2) : x % 2 ? 2 : 1;
  }
  const line = (axis: number): ParticleTarget => ({
    kind: 'sites',
    sites: {
      count: 3,
      positions: Float32Array.from({ length: 9 }, (_, k) => (k % 3 === axis ? (Math.floor(k / 3) - 1) * 6 : 0)),
      radii: new Float32Array(3).fill(3),
    },
  });
  const sites = (n: number): ParticleTarget =>
    shaped
      ? line(n === 2 ? 0 : 1)
      : {
          kind: 'sites',
          sites: {
            count: n,
            positions: Float32Array.from({ length: n * 3 }, (_, k) => (k % 3) * 2),
            radii: new Float32Array(n).fill(6),
          },
        };
  return {
    label: 'lattice',
    count: Count,
    targets,
    targetInfo: new Map([
      [1, { name: 'one' }],
      [2, { name: 'two' }],
    ]),
    targetMapping: new Map([
      [1, sites(2)],
      [2, sites(3)],
    ]),
    coordinates,
    getParticleLabel: (i) => `particle ${i}`,
    sourceData: { kind: 'test', name: 'test', data: {} },
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
  };
}

const ListOf = PluginStateTransform.BuiltIn({
  name: 'test-particle-slots-list-of',
  from: SO.Root,
  to: SO.Particle.List,
  params: { list: PD.Value<ParticleList>(undefined as any, { isHidden: true }) },
})({
  apply: ({ params }) => new SO.Particle.List(params.list, { label: 'lattice' }),
});

describe.skipIf(!WebGPU.module)('a slot view of particle tiles on WebGPU', () => {
  /**
   * eight particles in four tiles on a small canvas, their targets drawn with `structure` (the target params'): the
   * slot view's store-backed object, of `type`, draws as the flat view of the same tiles; a pick its slot
   */
  const slotsAsFlat = async (
    /** the type of the store's objects: of each where they are of several */
    type: string | string[],
    structure?: object,
    /** the targets of the list the flat view is of, and of the slot view's: the lattice's sites without */
    mappings?:
      | { flat: ParticleList['targetMapping']; slots: ParticleList['targetMapping'] }
      | ((plugin: HeadlessPluginContext) => Promise<ParticleList['targetMapping']>),
    /**
     * by distance (a perspective camera, a canvas of `size`): from `far` too (the focus' radius: 50 without), the slot
     * view's levels `levels` (its last object's, of `objects` objects: one without) and its image from there as the
     * flat view's; from `near` as well (a radius the copies reach across: a copy's center in one level's range, its
     * nearest point in a finer one's)
     */
    distances?: {
      size: number;
      far: number;
      levels: number;
      objects?: number;
      near?: number;
      /** levels made as a view wants them */
      onDemand?: boolean;
      /** with `onDemand`: the store's objects once a finer level is made (one more: its surface of another arena) */
      objectsNear?: number;
      /** with `onDemand` and next to no memory for the finer levels: let go from far, made again near */
      letGo?: boolean;
    },
    /**
     * with the sphere raster on (its split of the spheres small on screen); with a clip plane through the particles
     * and the ghost of what it removes drawn; a ray's pick from the side between two frames (a view of its own culled:
     * the frame after as the one before); with every particle marked, painted over and colored otherwise in turn
     * (`states`: each of its object's, whichever that is)
     */
    also?: { raster?: boolean; clipGhost?: boolean; ray?: boolean; states?: boolean },
  ) => {
    const size = distances?.size ?? 32;
    const spec = DefaultPluginSpec();
    const plugin = await createWebGPUPlugin(
      { ...spec, registry: [...(spec.registry ?? []), ...ParticlesRegistry] },
      { width: size, height: size },
    );
    // Node has no `ImageData` (`readDrawingBuffer` returns one); the setup restores stubbed globals after the file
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
    const clock = stepClock();
    try {
      await plugin.init();
      plugin.canvas3d!.setProps({
        camera: { mode: distances ? 'perspective' : 'orthographic' } as never,
        cameraFog: { name: 'off', params: {} },
        multiSample: { mode: 'off' } as never,
        postprocessing: { occlusion: { name: 'off', params: {} }, outline: { name: 'off', params: {} } },
        renderer: {
          ...plugin.canvas3d!.props.renderer,
          ...(also?.raster ? { sphereRaster: 'on', sphereRasterRadius: 64 } : { sphereRaster: 'off' }),
        } as never,
        ...(also?.clipGhost
          ? { clipGhost: { name: 'on', params: { ...PD.getDefaultValues(ClipGhostParams), alpha: 0.5 } } }
          : {}),
        // fewer pipelines to compile: no marking pass or pyramid
        marking: { enabled: false } as never,
        hiZ: { ...plugin.canvas3d!.props.hiZ, enabled: false, gpu: false },
      });
      // the lattice's first eight particles (z 0, y 0 and 30), both targets: four tiles of two
      const base = createList();
      const small: ParticleList = {
        ...base,
        count: 8,
        coordinates: base.coordinates.slice(0, 8 * 3),
        targets: (base.targets as Int32Array).slice(0, 8),
      };
      const tilesOf = async (targetMapping: ParticleList['targetMapping']) => {
        const list = await plugin
          .build()
          .toRoot()
          .apply(ListOf, { list: { ...small, targetMapping, _propertyData: Object.create(null) } })
          .commit();
        return plugin.build().to(list.ref).apply(ParticleTileSetFromList, { cells: 2 }).commit();
      };
      const made = typeof mappings === 'function' ? await mappings(plugin) : undefined;
      const tiles = await tilesOf(
        made ?? (mappings as { slots?: ParticleList['targetMapping'] })?.slots ?? small.targetMapping,
      );
      const flatTiles =
        mappings && !made ? await tilesOf((mappings as { flat: ParticleList['targetMapping'] }).flat) : tiles;
      const canvas = plugin.canvas3d!;
      const graphics = canvas.graphics as WebGPUContext;
      const { pending } = graphics.resources;
      /** a plane through the lattice's particles, turned off the axes */
      const Clip = {
        variant: 'instance' as const,
        objects: [
          {
            type: 'plane' as const,
            invert: false,
            position: Vec3.create(45, 15, 0),
            rotation: { axis: Vec3.create(0, 1, 0.3), angle: 70 },
            scale: Vec3.create(1, 1, 1),
            transform: Mat4.identity(),
          },
        ],
      };
      let time = now();
      /** the canvas' frame (not an image pass: fewer pipelines) once its work settled: two alike */
      const image = async (radius = 50) => {
        let image: number[] = [];
        canvas.commit(true);
        canvas.camera.setState(canvas.camera.getFocus(Vec3.create(45, 15, 0), radius), 0);
        // the levels of the view made first: two frames may be alike with what was made drawn by neither
        if (distances?.onDemand) await canvas.whenLevelsMade();
        for (let i = 0; i < 12; ++i) {
          const tracked = pending.trackedCount;
          // (a view is later than the one before: what it leaves is let go by that)
          await clock.pass(100);
          canvas.commit(true);
          canvas.requestDraw();
          canvas.tick((time += 100) as now.Timestamp, { isSynchronous: true });
          // the cull's read-backs landed, then the work they asked for
          await graphics.waitForGpuCommandsComplete();
          await new Promise((r) => setImmediate(r));
          await pending.whenReady();
          const next = Array.from((await graphics.readDrawingBuffer()).data);
          const same = pending.trackedCount === tracked && next.every((v, k) => v === image[k]);
          image = next;
          if (same) break;
        }
        return image;
      };
      /** the image from there once what it does not want was let go */
      const imageLetGo = async (radius: number) => {
        await image(radius);
        await clock.pass(LevelsOnDemandTimes.letGoCooldownMs + 100);
        return image(radius);
      };
      const render = async (slots: boolean, extra: object = {}) => {
        const view = await plugin
          .build()
          .to((slots ? tiles : flatTiles).ref)
          .apply(ParticleTilesView, { tiles: { name: 'ids', params: { ids: '0-3' } }, frame: 0, slots })
          .commit();
        const repr = await plugin
          .build()
          .to(view.ref)
          .apply(ParticlesRepresentation3D, {
            type: {
              name: 'target',
              params: {
                lodPixelSize: 0,
                ...(structure ? { structure } : {}),
                ...(also?.clipGhost ? { clip: Clip } : {}),
                ...extra,
              },
            },
            colorTheme: { name: 'particle-index', params: {} },
          } as never)
          .commit();
        return {
          view,
          repr,
          image: await image(),
          far: distances ? await image(distances.far) : [],
          near: distances?.near ? await image(distances.near) : [],
        };
      };
      /** the values of `a` more than 2 off `b`'s (a software Vulkan's blending one off here and there) */
      const differing = (a: number[], b: number[]) => {
        if (a.length !== b.length) return Math.max(a.length, b.length);
        let n = 0;
        for (let i = 0; i < a.length; ++i) if (Math.abs(a[i] - b[i]) > 2) n += 1;
        return n;
      };
      const flat = await render(false);
      await plugin.build().delete(flat.view.ref).commit();
      expect(new Set(flat.image).size).toBeGreaterThan(3);

      const { view, repr, image: slotImage, far: farImage, near: nearImage } = await render(true);
      const r = repr.data!.repr;
      // an object a merge of the store's members
      const stored = r.renderObjects as MergedGraphicsRenderObject[];
      const types = Array.isArray(type) ? type : new Array<string>(distances?.objects ?? 1).fill(type);
      expect(stored.map((ro) => ro.type).sort()).toEqual([...types].sort());
      for (const ro of stored) expect(ro.merged.source).toBeDefined();
      const object = stored[stored.length - 1];
      // a shape's mesh: a pixel's shade off at an edge (2 values of the image's 4096)
      expect(differing(slotImage, flat.image)).toBeLessThanOrEqual(mappings || distances ? size * size * 0.04 : 0);
      if (distances) {
        // the most levels an object of it has (its member's of the most: its lists')
        const levels = Math.max(
          ...stored.map((ro) => ro.merged.lodLevels[ro.merged.levelsMember()]?.ref.value.length ?? 0),
          ...stored.map((ro) => (ro.values as { lodLevels?: ValueCell<unknown[]> }).lodLevels?.ref.value.length ?? 0),
        );
        if (distances.levels >= 0) expect(levels).toBe(distances.levels);
        else expect(levels).toBeGreaterThan(1);
        expect(new Set(farImage).size).toBeGreaterThan(3);
        expect(differing(farImage, flat.far)).toBeLessThanOrEqual(farImage.length / 100);
        if (distances.near) {
          // a copy across a boundary drawn, at one level (the cull's and the draw's of one mind; a level picked by
          // its center's distance, the draw's by its nearest point's: some 7 % off). Its level the cull's, by its
          // reach from its particle: one near a boundary a level off the flat view's here and there
          expect(new Set(nearImage).size).toBeGreaterThan(3);
          expect(differing(nearImage, flat.near)).toBeLessThanOrEqual(nearImage.length / 50);
          if (distances.onDemand) {
            // a finer level's surface made for what the view is near: a member's levels of more than one surface
            const { merged } = object;
            const surfaces = merged.lodLevels.map(
              (cell) => new Set((cell?.ref.value as { isoBases?: number[] } | undefined)?.isoBases).size,
            );
            expect(Math.max(...surfaces)).toBeGreaterThan(1);
            if (distances.objectsNear) expect(r.renderObjects.length).toBe(distances.objectsNear);
            if (distances.letGo) {
              const most = () =>
                Math.max(
                  ...merged.lodLevels.map(
                    (cell) => new Set((cell?.ref.value as { isoBases?: number[] } | undefined)?.isoBases).size,
                  ),
                );
              // from far no copy at a finer level: let go once that is a while ago, the coarsest drawn as before
              let far = await imageLetGo(distances.far);
              expect(most()).toBe(1);
              expect(differing(far, farImage)).toBe(0);
              // near in one frame, then at rest: the canvas draws only what it is told to (an app's frame loop, no
              // frame requested), the levels that view wants made all the same
              canvas.camera.setState(canvas.camera.getFocus(Vec3.create(45, 15, 0), distances.near), 0);
              canvas.requestDraw();
              canvas.tick((time += 100) as now.Timestamp, { isSynchronous: true });
              for (let k = 0; k < 40 && most() === 1; ++k) {
                await clock.pass(50);
                await graphics.waitForGpuCommandsComplete();
                await pending.whenReady();
                canvas.tick((time += 100) as now.Timestamp, { isSynchronous: true });
              }
              expect(most()).toBeGreaterThan(1);
              // let go again from far
              far = await imageLetGo(distances.far);
              expect(most()).toBe(1);
              // near while a host holds the levels' work: none made, the coarsest drawn; made once released
              const held = r as unknown as { setLevelsHeld(held: boolean): void };
              held.setLevelsHeld(true);
              await image(distances.near);
              expect(most()).toBe(1);
              held.setLevelsHeld(false);
              const again = await image(distances.near);
              expect(most()).toBeGreaterThan(1);
              expect(differing(again, nearImage)).toBeLessThanOrEqual(nearImage.length / 100);
              // let go from far, then near with no frame: an image alone waits for what its view wants made (its
              // records read back, told, made)
              far = await imageLetGo(distances.far);
              expect(most()).toBe(1);
              canvas.camera.setState(canvas.camera.getFocus(Vec3.create(45, 15, 0), distances.near), 0);
              const shot = async () => Array.from((await plugin.getImageRaw({ width: size, height: size })).data);
              // its view primed till settled, then rendered once: no render to tell the store's records
              const renders = vi.spyOn(ImagePass.prototype as never as { renderOnce(): unknown }, 'renderOnce');
              const atOnce = await shot();
              expect(renders).toHaveBeenCalledTimes(1);
              renders.mockRestore();
              expect(most()).toBeGreaterThan(1);
              await image(distances.near);
              const atRest = await shot();
              expect(differing(atOnce, atRest)).toBeLessThanOrEqual(atRest.length / 100);
            }
          }
        }
      }
      if (also?.ray) {
        // a view of its own between two frames: the store's cull the ray's, then the frame's again. The ray along the
        // camera's direction from its distance (the ray's camera has the frame's near and far), through the second
        // particle's sites
        const { position, target } = canvas.camera.state;
        const direction = Vec3.normalize(Vec3(), Vec3.sub(Vec3(), target, position));
        const origin = Vec3.scaleAndAdd(Vec3(), Vec3.create(30, 2, 4), direction, -Vec3.distance(target, position));
        // the frame's own picks, at each particle
        const { coordinates } = createList();
        const points = Array.from({ length: coordinates.length / 3 }, (_, e) => {
          const { viewport, projectionView } = canvas.camera;
          const p = cameraProject(Vec4(), Vec3.fromArray(Vec3(), coordinates, e * 3), viewport, projectionView);
          return Vec2.create(p[0] / graphics.pixelRatio, p[1] / graphics.pixelRatio);
        });
        const ids = async () => (await canvas.queryIds(points)).map((id) => id && [id.objectId, id.instanceId]);
        const ofFrame = await ids();
        expect(ofFrame.filter((id) => !!id).length).toBeGreaterThan(1);
        await image();
        let picked: ReturnType<ReturnType<NonNullable<typeof canvas.asyncIdentify>>['tryGet']>;
        // the first none: the kernel resolving a store's picks compiling
        for (let k = 0; k < 4 && !picked; ++k) {
          const pick = canvas.asyncIdentify(Ray3D.create(origin, direction))!;
          picked = pick.tryGet();
          await until(async () => {
            await graphics.waitForGpuCommandsComplete();
            await pending.whenReady();
            return (picked = pick.tryGet()) !== 'pending';
          });
        }
        expect(picked).not.toBe('pending');
        expect(stored.map((ro) => ro.id)).toContain((picked as { id: { objectId: number } } | undefined)?.id.objectId);
        // after the ray's, no frame drawn between, those of the frame still: its view culled again
        expect(await ids()).toEqual(ofFrame);
        expect(differing(await image(), slotImage)).toBe(0);
      }
      if (also?.states) {
        const list = view.cell!.obj!.data;
        const overpaint = (layers: { loci: Particle.Loci; color: number; clear: boolean }[]) => {
          r.setState({ overpaint: { kind: 'particle-loci', layers } as never });
          canvas.update(r);
          canvas.commit(true);
        };
        // a slot marked, then painted over: its particle's pixels alone (its object's markers and texels, the other
        // objects' not), and as before once taken back
        const changed = (to: number[]) => {
          const pixels = new Set<number>();
          for (let i = 0; i < to.length; ++i) if (Math.abs(to[i] - slotImage[i]) > 2) pixels.add(i >> 2);
          return pixels;
        };
        const marked: Set<number>[] = [];
        for (let i = 0; i < list.count; ++i) {
          const loci = Particle.Loci(list, OrderedSet.ofSingleton(i));
          expect(r.mark(loci, MarkerAction.Highlight)).toBe(true);
          marked.push(changed(await image()));
          expect(marked[i].size).toBeGreaterThan(0);
          expect(r.mark(loci, MarkerAction.RemoveHighlight)).toBe(true);
          expect(differing(await image(), slotImage)).toBe(0);
          overpaint([{ loci, color: 0xff0000, clear: false }]);
          const painted = changed(await image());
          expect(painted.size).toBeGreaterThan(0);
          // the pixels of the same particle
          let shared = 0;
          for (const p of painted) if (marked[i].has(p)) shared += 1;
          expect(shared).toBeGreaterThan(Math.min(painted.size, marked[i].size) / 2);
          overpaint([]);
          expect(differing(await image(), slotImage)).toBe(0);
        }
        // no two particles' marks of the same pixels (a mark of another object's member the same pixels twice)
        for (let i = 0; i < marked.length; ++i) {
          for (let j = i + 1; j < marked.length; ++j) {
            let both = 0;
            for (const p of marked[i]) if (marked[j].has(p)) both += 1;
            expect(both).toBeLessThanOrEqual(Math.min(marked[i].size, marked[j].size) / 4);
          }
        }
        // colored otherwise, every object: one color but the background's, then as before
        const recolor = (colorTheme: object) =>
          plugin
            .build()
            .to(repr.ref)
            .update(ParticlesRepresentation3D, (old) => ({ ...old, colorTheme }) as never)
            .commit();
        await recolor({ name: 'uniform', params: { value: 0xff0000 } });
        const uniform = await image();
        let offRed = 0;
        for (let i = 0; i < uniform.length; i += 4) {
          const background = Math.abs(uniform[i] - uniform[0]) <= 2 && Math.abs(uniform[i + 1] - uniform[1]) <= 2;
          // shaded red: no green or blue above the red
          if (!background && (uniform[i + 1] > uniform[i] || uniform[i + 2] > uniform[i])) offRed += 1;
        }
        expect(offRed).toBe(0);
        expect(differing(uniform, slotImage)).toBeGreaterThan(0);
        await recolor({ name: 'particle-index', params: {} });
        expect(differing(await image(), slotImage)).toBe(0);
      }
      // a pick: an instance's particle its slot
      const slots = view.cell!.obj!.data;
      const loci = r.getLoci({ objectId: object.id, instanceId: 0, groupId: 0 }) as Particle.Loci;
      expect(Particle.isLoci(loci)).toBe(true);
      expect(loci.particles).toBe(slots);
      expect(OrderedSet.getAt(loci.indices, 0)).toBeLessThan(slots.count);
      // within the object's distances alone (`lod`): none of it from nearer than its least one
      await plugin.build().delete(view.ref).commit();
      const beyond = await render(true, { lod: Vec3.create(1e5, 1e6, 0) });
      expect(new Set(beyond.image).size).toBeLessThan(new Set(slotImage).size);
      expect(differing(beyond.image, slotImage)).toBeGreaterThan(20);
      expect(graphics.takeErrors?.() ?? []).toEqual([]);
      // the pixels drawn from afar
      let covered = 0;
      for (let i = 0; i < farImage.length; i += 4) {
        if (farImage[i] !== farImage[0] || farImage[i + 1] !== farImage[1]) covered += 1;
      }
      return covered;
    } finally {
      plugin.dispose();
      await clock.stop();
    }
  };

  it('draws as the flat view of the same tiles; a pick its slot: eight particles in four tiles, a small canvas', async () => {
    await slotsAsFlat('spheres');
  }, 60_000);

  // shape targets of meshes (a host's own geometry): one of levels of detail and one of none, one object of the store,
  // each at its own stages
  it(
    "draws shape targets' meshes as the flat view of the same tiles, one of levels and one of none by one object",
    {
      tags: ['medium'],
    },
    async () => {
      const ball = (radius: number, detail: number) => {
        const state = MeshBuilder.createState(256, 128);
        addSphere(state, Vec3(), radius, detail);
        return MeshBuilder.getMesh(state);
      };
      const shape = (mesh: Mesh): ParticleTarget => ({
        kind: 'shape',
        shape: Shape.create(
          'ball',
          {},
          mesh,
          () => Color(0xffffff),
          () => 1,
          () => '',
        ),
      });
      const targets = () =>
        new Map([
          [1, shape(ball(4, 1))],
          [2, shape(setMeshLodLevels(ball(6, 2), [{ mesh: ball(9, 0), error: 3 }], 1))],
        ]);
      await slotsAsFlat(
        'mesh',
        undefined,
        { flat: targets(), slots: targets() },
        { size: 64, far: 150, levels: 2, objects: 1 },
      );
    },
    60_000,
  );

  // levels of detail on a store of meshes: its members' ranges of their indices, of one set of ranges
  it(
    "draws a store's meshes at the levels of their distances, as the flat view",
    { tags: ['medium'] },
    async () => {
      const ball = (radius: number, detail: number) => {
        const state = MeshBuilder.createState(256, 128);
        addSphere(state, Vec3(), radius, detail);
        return MeshBuilder.getMesh(state);
      };
      // a coarser level a larger ball (seen where drawn), from where a pixel covers 3 Å
      const shape = (radius: number, levels: boolean): ParticleTarget => ({
        kind: 'shape',
        shape: Shape.create(
          'ball',
          {},
          levels ? setMeshLodLevels(ball(radius, 2), [{ mesh: ball(radius * 1.5, 0), error: 3 }], 1) : ball(radius, 2),
          () => Color(0xffffff),
          () => 1,
          () => '',
        ),
      });
      const targets = (levels: boolean) =>
        new Map([
          [1, shape(4, levels)],
          [2, shape(6, levels)],
        ]);
      const at = (levels: boolean) =>
        slotsAsFlat(
          'mesh',
          undefined,
          { flat: targets(levels), slots: targets(levels) },
          { size: 64, far: 150, levels: levels ? 2 : 0 },
        );
      // from afar the coarser level: more of the image than the finest alone
      expect(await at(true)).toBeGreaterThan(1.5 * (await at(false)));
      // no copy at its far level (one octahedron, surfaces made on the CPU) in any view here: the store has none (its
      // start, a target's radius over at least a pixel, `getTargetFarStart`, nearer than a view from 150 is)
      await slotsAsFlat(
        'mesh',
        {
          type: 'blob-surface',
          quality: 'custom',
          resolution: 2,
          lodTolerance: 4,
          tryUseGpu: false,
          lodFarPixels: 1,
        },
        undefined,
        { size: 64, far: 100, levels: 4 },
      );
    },
    120_000,
  );

  const structureTargets = (example: string) => async (plugin: HeadlessPluginContext) => {
    const data = await plugin.builders.data.rawData({ data: readExample(example).toString(), label: example });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'mmcif');
    const model = await plugin.builders.structure.createModel(trajectory);
    const structure = (await plugin.builders.structure.createStructure(model)).cell!.obj!.data;
    const target: ParticleTarget = { kind: 'structure', structure };
    return new Map([
      [1, target],
      [2, target],
    ]);
  };
  const crambin = structureTargets('1crn.cif');
  const cartoon = (lodTolerance: number) => ({ type: 'cartoon', quality: 'medium', lodTolerance });
  // a target of many points, over 2,048 (crambin's trace 50 times, a copy 0.3 Å along z from the
  // one before): one member, one record of the cull
  const long = async (plugin: HeadlessPluginContext) => {
    const [[, target]] = await crambin(plugin);
    if (target.kind !== 'structure') throw new Error('a structure target expected');
    const one = await createStructureSiteTrace(SyncRuntimeContext, target.structure);
    const times = 50;
    const tile = <A extends Float32Array | Uint8Array>(a: A) => {
      const out = new (a.constructor as new (n: number) => A)(a.length * times);
      for (let k = 0; k < times; ++k) out.set(a, k * a.length);
      return out;
    };
    const positions = tile(one.positions);
    for (let i = 0; i < positions.length; i += 3) positions[i + 2] += Math.floor(i / 3 / one.count) * 0.3;
    const trace = {
      count: one.count * times,
      positions,
      directions: tile(one.directions),
      kinds: tile(one.kinds),
      caps: tile(one.caps),
      before: tile(one.before),
      after: tile(one.after),
    };
    expect(trace.count).toBeGreaterThan(2048);
    const sites = { count: 1, positions: new Float32Array(3), radii: new Float32Array(1).fill(30), trace };
    const many: ParticleTarget = { kind: 'sites', sites };
    return new Map([
      [1, many],
      [2, many],
    ]);
  };

  // a store of tubes: a trace drawn from its control points, at the grid of an instance's distance
  it(
    "draws targets' cartoons as tubes, at the levels of their distances, as the flat view",
    { tags: ['medium'] },
    async () => {
      await slotsAsFlat('tubes', cartoon(0), crambin);
      await slotsAsFlat('tubes', cartoon(2), crambin, { size: 64, far: 400, levels: -1 });
      // the ghost of what a clip plane removes: the strips (the flat view's by its distance, at 8 pixels its strips too)
      const strips = { ...cartoon(8), lodFarPixels: 1 };
      await slotsAsFlat('tubes', strips, crambin, { size: 64, far: 400, levels: -1 }, { clipGhost: true });
    },
    120_000,
  );

  it(
    "draws targets' cartoons of many points as one tube each, as the flat view",
    { tags: ['medium'] },
    async () => {
      // (the coarsest grid: the points are what is told)
      const coarse = { quality: 'lowest' };
      await slotsAsFlat('tubes', { ...cartoon(0), ...coarse }, long);
      await slotsAsFlat('tubes', { ...cartoon(2), ...coarse }, long, { size: 64, far: 400, levels: -1 });
    },
    120_000,
  );

  // a store's objects: its members merged by kind, tubes by their finest grid; each drawn and picked as in a store of
  // its own
  const ball = (): ParticleTarget => {
    const state = MeshBuilder.createState(256, 128);
    addSphere(state, Vec3(), 5, 1);
    const mesh = MeshBuilder.getMesh(state);
    return {
      kind: 'shape',
      shape: Shape.create(
        'ball',
        {},
        mesh,
        () => Color(0xffffff),
        () => 1,
        () => '',
      ),
    };
  };
  // a shape's mesh and a structure: as spheres, as a cartoon's tube
  const mixed = async (plugin: HeadlessPluginContext) => {
    const [[, structure]] = await crambin(plugin);
    return new Map([
      [1, ball()],
      [2, structure],
    ]);
  };

  it(
    'draws targets of a mesh and of spheres as the flat view: an object a kind',
    { tags: ['medium'] },
    async () => {
      await slotsAsFlat(['mesh', 'spheres'], undefined, mixed);
      // the objects' one cull: the raster's split of the spheres with a mesh beside them, the ghost of what a clip
      // plane removes of both, a ray's view between two frames
      await slotsAsFlat(['mesh', 'spheres'], undefined, mixed, undefined, { raster: true, ray: true });
      await slotsAsFlat(['mesh', 'spheres'], undefined, mixed, undefined, { clipGhost: true });
      // a particle's marks and layers its object's, a color theme every object's
      await slotsAsFlat(['mesh', 'spheres'], undefined, mixed, undefined, { states: true });
    },
    120_000,
  );

  it(
    'draws targets of a mesh and of a tube as the flat view, a view culled once for both',
    { tags: ['medium'] },
    async () => {
      await slotsAsFlat(['mesh', 'tubes'], cartoon(0), mixed);
      // objects of level ranges of their own (a mesh without, a tube's): a view still culled once, not by each
      const asked = PagedShareCounts.asked;
      const culled = PagedShareCounts.culled;
      const rows = PagedShareCounts.rows;
      await slotsAsFlat(['mesh', 'tubes'], cartoon(2), mixed, { size: 64, far: 400, levels: -1, near: 12 });
      expect(PagedShareCounts.asked - asked).toBeGreaterThan(4);
      // the stage rows made as each object joined, not as the store's pages were written or its objects culled
      expect(PagedShareCounts.rows - rows).toBeLessThanOrEqual(2);
      expect((PagedShareCounts.culled - culled) * 4).toBeLessThanOrEqual((PagedShareCounts.asked - asked) * 3);
    },
    120_000,
  );

  it(
    'draws targets of tubes of two grids as the flat view: an object a grid',
    { tags: ['medium'] },
    async () => {
      // a target of few points and one of many: the latter from a coarser grid on by the memory of its indices
      // (`cartoonLodMemory`), an object of its own
      const grids = async (plugin: HeadlessPluginContext) => {
        const [[, few]] = await crambin(plugin);
        const [[, many]] = await long(plugin);
        return new Map([
          [1, few],
          [2, many],
        ]);
      };
      const limited = (lodTolerance: number) => ({ ...cartoon(lodTolerance), quality: 'highest', cartoonLodMemory: 8 });
      await slotsAsFlat(['tubes', 'tubes'], limited(0), grids);
      await slotsAsFlat(['tubes', 'tubes'], limited(2), grids, { size: 64, far: 400, levels: -1, near: 12 });
    },
    120_000,
  );

  // a store of meshes: its targets' surfaces at their one level (no levels of detail a member)
  for (const surface of ['blob-surface', 'gaussian-surface', 'molecular-surface']) {
    it(
      `draws targets as ${surface} meshes as the flat view of the same tiles`,
      { tags: ['medium'] },
      async () => {
        await slotsAsFlat('mesh', {
          type: surface,
          quality: 'custom',
          resolution: 2,
          lodTolerance: 0,
          tryUseGpu: false,
        });
      },
      60_000,
    );
  }

  // a store of surfaces made on the GPU (in the vertex arena), without levels of detail: a surface a target
  for (const surface of ['blob-surface', 'gaussian-surface', 'molecular-surface']) {
    it(
      `draws targets as ${surface}s made on the GPU as the flat view of the same tiles`,
      { tags: ['medium'] },
      async () => {
        await slotsAsFlat('texture-mesh', {
          type: surface,
          quality: 'custom',
          resolution: 2,
          lodTolerance: 0,
          tryUseGpu: true,
        });
      },
      60_000,
    );
  }

  // with levels of detail: a target's member its coarsest level's surface, a finer one made where a view is near
  for (const surface of ['gaussian-surface', 'molecular-surface']) {
    it(
      `draws targets as ${surface}s made on the GPU at the level of their distance, a finer one made near`,
      { tags: ['medium'] },
      async () => {
        await slotsAsFlat(
          'texture-mesh',
          { type: surface, quality: 'custom', resolution: 1, lodTolerance: 4, tryUseGpu: true },
          undefined,
          // from far a target a few pixels still (past the coarsest level's boundary: 1 Å a pixel); its levels six grids
          // and its octahedron
          { size: 64, far: 100, levels: 7, near: 6, onDemand: true },
        );
      },
      120_000,
    );
  }

  it(
    'draws a target as surfaces made on the GPU in two arenas, a finer level by the object of its arena',
    { tags: ['medium'] },
    async () => {
      await slotsAsFlat(
        'texture-mesh',
        // no cap of what the near plane cuts (a view from within the targets): a store's surfaces have none
        {
          type: 'gaussian-surface',
          quality: 'custom',
          resolution: 1,
          // the first view's copies between two levels' starts whatever their factors (`LevelSpread`), by the store's
          // sphere about a particle and by the flat view's own, which is smaller
          lodTolerance: 4.6,
          lodFade: 0,
          tryUseGpu: true,
          solidInterior: false,
        },
        // a structure whose finest surface is past an arena of small pages' (its coarsest in one)
        structureTargets('1cbs_updated.cif'),
        // (from the first view already: an object of that arena made with it)
        { size: 64, far: 200, levels: 7, near: 12, onDemand: true, objects: 2, objectsNear: 2 },
      );
    },
    120_000,
  );

  it(
    'colors a target of surfaces in two arenas by its atoms, each object with its groups elsewhere',
    { tags: ['medium'] },
    async () => {
      await slotsAsFlat(
        'texture-mesh',
        {
          type: 'gaussian-surface',
          quality: 'custom',
          resolution: 1,
          lodTolerance: 4.6,
          lodFade: 0,
          tryUseGpu: true,
          solidInterior: false,
          // near and far
          colorLevels: [{ coloring: 'element', until: 1e6, carbonColor: 'element' }],
        },
        // a target of small pages alone before it: the other's groups after its atoms in one object, not in the other
        async (plugin) => {
          const [[, small]] = await crambin(plugin);
          const [[, large]] = await structureTargets('1cbs_updated.cif')(plugin);
          return new Map([
            [1, small],
            [2, large],
          ]);
        },
        { size: 64, far: 200, levels: 7, near: 12, onDemand: true, objects: 2, objectsNear: 2 },
      );
    },
    120_000,
  );

  it(
    'lets a finer level of a surface made on the GPU go over its memory, and makes it again near, not while held',
    { tags: ['medium'] },
    async () => {
      await slotsAsFlat(
        'texture-mesh',
        {
          type: 'gaussian-surface',
          quality: 'custom',
          resolution: 1,
          lodTolerance: 4,
          tryUseGpu: true,
          gaussianLodMemory: 0.001,
        },
        undefined,
        { size: 64, far: 100, levels: 7, near: 6, onDemand: true, letGo: true },
      );
    },
    120_000,
  );

  it(
    'draws as the flat view of the same tiles, tiles let go and added again; picks a particle by its slot',
    { tags: ['medium'] },
    async () => {
      const spec = DefaultPluginSpec();
      const plugin = await createWebGPUPlugin(
        { ...spec, registry: [...(spec.registry ?? []), ...ParticlesRegistry] },
        { width: Size, height: Size },
      );
      try {
        await plugin.init();
        plugin.canvas3d!.setProps({
          camera: { mode: 'orthographic' } as never,
          cameraFog: { name: 'off', params: {} },
          multiSample: { mode: 'off' } as never,
          postprocessing: { occlusion: { name: 'off', params: {} }, outline: { name: 'off', params: {} } },
          // impostors alone: the sphere raster (`auto`) takes the slot store, culled on the GPU, not the flat view's
          // objects, and decides a sphere's edge pixels unlike the impostors
          renderer: { ...plugin.canvas3d!.props.renderer, sphereRaster: 'off' },
        });
        const list = await plugin.build().toRoot().apply(ListOf, { list: createList() }).commit();
        const tiles = await plugin.build().to(list.ref).apply(ParticleTileSetFromList, { cells: 2 }).commit();

        const image = async () => {
          for (let i = 0; i < 4; ++i) {
            await plugin.getImageRaw({ width: Size, height: Size });
            // the cull's read-backs landed (a room overflowed asks for another cull, tracked once it is read: on a slow
            // device, a software Vulkan's, after the frame), then the work they asked for
            await plugin.canvas3d!.graphics.waitForGpuCommandsComplete();
            await new Promise((r) => setImmediate(r));
            await plugin.canvas3d!.graphics.resources.pending.whenReady();
            const camera = plugin.canvas3d!.camera;
            camera.setState(camera.getFocus(Vec3.create(45, 45, 45), 70), 0);
          }
          return Array.from((await plugin.getImageRaw({ width: Size, height: Size })).data);
        };

        /** the image of a view of `ids`, its representation colored by particle index (by slot: the same colors) */
        const render = async (ids: string, slots: boolean) => {
          const view = await plugin
            .build()
            .to(tiles.ref)
            .apply(ParticleTilesView, { tiles: { name: 'ids', params: { ids } }, frame: 0, slots })
            .commit();
          const repr = await plugin
            .build()
            .to(view.ref)
            .apply(ParticlesRepresentation3D, {
              // no levels: an instance's level is its cell's, and the cells differ (the store's one grid, the flat view's a grid a member)
              type: { name: 'target', params: { lodPixelSize: 0 } },
              colorTheme: { name: 'particle-index', params: {} },
            } as never)
            .commit();
          return { view, repr, image: await image() };
        };
        const flatImage = async (ids: string) => {
          const { view, image } = await render(ids, false);
          await plugin.build().delete(view.ref).commit();
          return image;
        };

        /**
         * the values of `a` more than 2 off `b`'s: the store's draw and the flat one alike but for rounding (a software
         * Vulkan's blending one off here and there)
         */
        const differing = (a: number[], b: number[]) => {
          if (a.length !== b.length) return Math.max(a.length, b.length);
          let n = 0;
          for (let i = 0; i < a.length; ++i) if (Math.abs(a[i] - b[i]) > 2) n += 1;
          return n;
        };
        const allFlat = await flatImage('0-7');
        const someFlat = await flatImage('0, 2, 5');
        expect(new Set(allFlat).size).toBeGreaterThan(3);
        expect(someFlat).not.toEqual(allFlat);

        const { view, repr, image: allSlots } = await render('0-7', true);
        const r = repr.data!.repr;
        // one object of the store's instances
        expect(r.renderObjects).toHaveLength(1);
        const object = r.renderObjects[0] as MergedGraphicsRenderObject;
        expect(object.merged.source).toBeDefined();
        expect(differing(allSlots, allFlat)).toBe(0);

        const setIds = async (ids: string) => {
          await plugin
            .build()
            .to(view.ref)
            .update(ParticleTilesView, (old) => ({ ...old, tiles: { name: 'ids', params: { ids } } }))
            .commit();
          return image();
        };
        // tiles let go: their instances gaps, drawn by none; the object kept
        expect(await setIds('0, 2, 5')).toEqual(someFlat);
        expect(r.renderObjects[0]).toBe(object);
        // added again: in the gaps' place or after them
        expect(differing(await setIds('0-7'), allFlat)).toBe(0);
        expect(r.renderObjects[0]).toBe(object);

        // a pick: an instance's particle its slot
        const slots = view.cell!.obj!.data;
        const loci = r.getLoci({ objectId: object.id, instanceId: 0, groupId: 0 }) as Particle.Loci;
        expect(Particle.isLoci(loci)).toBe(true);
        expect(loci.particles).toBe(slots);
        const slot = OrderedSet.getAt(loci.indices, 0);
        expect(slot).toBeGreaterThanOrEqual(0);
        expect(slot).toBeLessThan(slots.count);
        // marked by slot: the store's layer, the object's markers
        expect(r.mark(loci, MarkerAction.Highlight)).toBe(true);
        expect((object.values as any).markerAverage.ref.value).toBeGreaterThan(0);
        expect(r.mark(loci, MarkerAction.RemoveHighlight)).toBe(true);
        expect((object.values as any).markerAverage.ref.value).toBe(0);

        // the same slot list colored otherwise: what is marked kept, the object too (not laid out again)
        const recolor = (colorTheme: object) =>
          plugin
            .build()
            .to(repr.ref)
            .update(ParticlesRepresentation3D, (old) => ({ ...old, colorTheme }) as never)
            .commit();
        expect(r.mark(loci, MarkerAction.Highlight)).toBe(true);
        await recolor({ name: 'uniform', params: { value: 0xff0000 } });
        expect(r.renderObjects[0]).toBe(object);
        expect((object.values as any).markerAverage.ref.value).toBeGreaterThan(0);
        await recolor({ name: 'particle-index', params: {} });
        expect(r.mark(loci, MarkerAction.RemoveHighlight)).toBe(true);
        expect(differing(await image(), allFlat)).toBe(0);

        // a layer by slot: the store's texels (its define on), the object kept; none again, as before
        // as the plugin applies a state: the canvas told
        const overpaint = (layers: { loci: Particle.Loci; color: number; clear: boolean }[]) => {
          r.setState({ overpaint: { kind: 'particle-loci', layers } as never });
          plugin.canvas3d!.update(r);
          plugin.canvas3d!.commit(true);
        };
        // every slot by its index (not every loci: the store indices of the slots)
        const all = Particle.Loci(slots, OrderedSet.ofBounds(0, slots.count));
        overpaint([{ loci: all, color: 0xff0000, clear: false }]);
        expect((object.values as any).dOverpaint.ref.value).toBe(true);
        const painted = await image();
        expect(painted).not.toEqual(allFlat);
        expect(r.renderObjects[0]).toBe(object);
        // the view's tiles let go and added again: the pages written their texels by the layers again, the others kept
        expect(await setIds('0, 2, 5')).not.toEqual(someFlat);
        expect(await setIds('0-7')).toEqual(painted);
        expect(r.renderObjects[0]).toBe(object);
        overpaint([]);
        expect((object.values as any).dOverpaint.ref.value).toBe(false);
        expect(differing(await image(), allFlat)).toBe(0);

        // picks through the canvas, its frames multi-sampled over time: the canvas' frame the culled one. The first an
        // async one drawn incomplete (a draw skipped, as while a program compiles), then again as work settles: of the
        // canvas' frame then, not one of its own
        const canvas = plugin.canvas3d!;
        canvas.setProps({ multiSample: { mode: 'temporal' } as never });
        canvas.requestDraw();
        for (let i = 0; i < 3; ++i) canvas.tick(now(), { isSynchronous: true });
        // the pick's render reads the skipped draws before and after: one more after
        const stats = canvas.graphics.stats as { skippedDraws: number };
        let skipped = stats.skippedDraws;
        let reads = 0;
        Object.defineProperty(stats, 'skippedDraws', {
          configurable: true,
          get: () => (++reads === 2 ? ++skipped : skipped),
          set: (v: number) => {
            skipped = v;
          },
        });
        const pick = canvas.asyncIdentify(Vec2.create(Size / 2, Size / 2))!;
        Object.defineProperty(stats, 'skippedDraws', { configurable: true, writable: true, value: skipped });
        expect(pick.tryGet()).toBe('pending');
        // work settled since: drawn again
        await canvas.graphics.resources.pending.track(Promise.resolve(), 'test settle');
        await until(async () => {
          if (pick.tryGet() !== 'pending') return true;
          canvas.tick(now(), { isSynchronous: true });
          await canvas.graphics.resources.pending.whenReady();
          return false;
        });
        // the first pixel of a coarse grid that hits (the lattice's particles apart)
        let objectId: number | undefined;
        for (let y = 4; y < Size && objectId === undefined; y += 8) {
          for (let x = 4; x < Size && objectId === undefined; x += 8) {
            const hit = await identifyRead(canvas, Vec2.create(x, y));
            if (hit) objectId = hit.id.objectId;
          }
        }
        expect(objectId).toBe(object.id);

        expect(plugin.canvas3d!.graphics.takeErrors?.() ?? []).toEqual([]);
      } finally {
        plugin.dispose();
      }
    },
    120_000,
  );

  it(
    "draws a coarse node's spheres larger by its pose's scale, as sprites as rasterized",
    { tags: ['medium'] },
    async () => {
      // the lattice a tile a particle (4³ tiles), its levels: the root a sample of it (one particle) drawn 4 times larger
      const bytes = writeParticlePack(createList(), { tiles: 4, levels: true });
      const file = Asset.File(new File([bytes], 'lattice.mspk'));
      const spec = DefaultPluginSpec();
      // one plugin for the draws (a new one compiles the pipelines again), the scene before removed
      const plugin = await createWebGPUPlugin(
        { ...spec, registry: [...(spec.registry ?? []), ...ParticlesRegistry] },
        { width: Size, height: Size },
      );
      /**
       * the pixels drawn (`sphereRaster` off: sprites; only: the raster) of the root node alone, or of the lattice's
       * tiles (`base`: 16 particles seen along z, the others behind them)
       */
      const drawn = async (raster: 'off' | 'only', base: boolean) => {
        await plugin.clear();
        // committed empty: the next scene's camera reset immediate, as on a new canvas (else a transition from the last)
        plugin.canvas3d!.commit(true);
        if (raster === 'only' && !plugin.canvas3d!.graphics.capabilities.atomicMinMax64) return undefined;
        plugin.canvas3d!.setProps({
          renderer: { sphereRaster: raster, sphereRasterRadius: 64, backgroundColor: 0x000000 as never },
          camera: { mode: 'orthographic' } as never,
          cameraFog: { name: 'off', params: {} },
          multiSample: { mode: 'off' } as never,
          postprocessing: { occlusion: { name: 'off', params: {} }, outline: { name: 'off', params: {} } },
        });
        const tiles = await plugin
          .build()
          .toRoot()
          .apply(ParticleTileSetFromPack, { source: { name: 'file', params: file }, levels: true } as never)
          .commit();
        const levels = tiles.data!.set.levels!;
        // a camera given that sees the set: the tiles themselves at the default detail, the root alone where any
        // detail is too fine
        const camera = {
          snapshot: {
            mode: 'perspective' as const,
            fov: Math.PI / 4,
            position: Vec3.create(45, 45, 400),
            target: Vec3.create(45, 45, 0),
            up: Vec3.create(0, 1, 0),
            minNear: 1,
          },
          width: 512,
          height: 512,
        };
        const detailPixels = base ? 4 : 1e9;
        const view = await plugin
          .build()
          .to(tiles.ref)
          .apply(ParticleTilesView, {
            tiles: { name: 'camera', params: { minPixels: 0, occlusion: false, follow: false, detailPixels, camera } },
            frame: 0,
            slots: true,
          } as never)
          .commit();
        const shown = Array.from(ParticleTileView.of(view.data!)!.tiles);
        if (base) expect(shown.length).toBe(64);
        else expect(shown).toEqual([levels.getNode(levels.count, 0)]);
        await plugin
          .build()
          .to(view.ref)
          .apply(ParticlesRepresentation3D, {
            type: { name: 'target', params: { lodPixelSize: 0 } },
            colorTheme: { name: 'uniform', params: { value: 0x00ff00 } },
          } as never)
          .commit();
        for (let i = 0; i < 4; ++i) {
          await plugin.getImageRaw({ width: Size, height: Size });
          // the cull's read-backs landed (a room overflowed asks for another cull, tracked once it is read: on a slow
          // device, a software Vulkan's, after the frame), then the work they asked for
          await plugin.canvas3d!.graphics.waitForGpuCommandsComplete();
          await new Promise((r) => setImmediate(r));
          await plugin.canvas3d!.graphics.resources.pending.whenReady();
          const camera = plugin.canvas3d!.camera;
          camera.setState(camera.getFocus(Vec3.create(45, 45, 45), 90), 0);
        }
        const { data } = await plugin.getImageRaw({ width: Size, height: Size });
        expect(plugin.canvas3d!.graphics.takeErrors?.() ?? []).toEqual([]);
        let n = 0;
        for (let i = 0; i < data.length; i += 4) if (data[i + 1] > 40) n += 1;
        return n;
      };
      try {
        await plugin.init();
        for (const raster of ['off', 'only'] as const) {
          const lattice = await drawn(raster, true);
          if (lattice === undefined) continue;
          const root = (await drawn(raster, false))!;
          // a particle of the lattice drawn as it is, the root's 4 times larger: about 16 times its area (its sites
          // overlap more, the discs of whole pixels)
          const one = lattice / 16;
          expect(root, raster).toBeGreaterThan(8 * one);
          expect(root, raster).toBeLessThan(24 * one);
        }
      } finally {
        plugin.dispose();
      }
    },
    120_000,
  );
});
