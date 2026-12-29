/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { readFileSync } from 'node:fs';
import { createRequire } from 'node:module';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { Ray3D } from '@molstar/core/math/geometry/primitives/ray3d';
import { Task } from '@molstar/core/task';
import { Asset } from '@molstar/core/util/assets';
import { Color } from '@molstar/core/util/color';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { LodUnit } from '@molstar/graphics/gl/lod-range';
import { VisualBands } from '@molstar/graphics/repr/visual-bands';
import type { PluginContext } from '@molstar/engine/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { ParticlesRegistry } from '@molstar/engine/particles-registry';
import {
  clearParticleLayers,
  getParticleLayerCells,
  getParticleLayerColors,
  getParticleLayerBands,
  type ParticleLayer,
  type ParticleLayersSpec,
  setParticleLayers,
} from '@molstar/engine/state/helpers/particle-layers';
import { RelionStarParticlesProvider } from '@molstar/engine/state/formats/particles/star';
import { ParticleListWithTargets } from '@molstar/engine/state/transforms/particles/ops';
import { ParticlesRepresentation3D } from '@molstar/engine/state/transforms/particles/representation';
import { defaultImagePassParams } from '@molstar/engine-headless/screenshot';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import type { GraphicsRenderObject } from '@molstar/graphics/gl/render-object';
import { SegmentTexels } from '@molstar/graphics/gl/renderable/schema';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const readExample = (name: string) => readFileSync(new URL(`../../../../../data/examples/${name}`, import.meta.url));

const Size = 128;

const require = createRequire(import.meta.url);
let glModule: typeof import('gl') | undefined;
try {
  glModule = require('gl') as typeof import('gl');
  glModule(1, 1)?.getExtension('STACKGL_destroy_context')?.destroy();
} catch {
  glModule = undefined;
}
/** the list's first particles: a few copies of the target, the view over all of them */
const Particles = 6;

type Kind = 'spacefill' | 'cartoon' | 'gaussian-surface' | 'blob-surface' | 'molecular-surface';

interface Scene {
  plugin: PluginContext;
  list: { ref: string };
  /** the view's distance from the camera plane to the scene's center, and the scene's radius (Å) */
  distance: number;
  radius: number;
}

let scene: Scene | undefined;

/** the plugin's spec: the default's with the particles' registry */
function getSpec() {
  const spec = DefaultPluginSpec();
  return { ...spec, registry: [...(spec.registry ?? []), ...ParticlesRegistry] };
}

async function createScene(plugin: PluginContext): Promise<Scene> {
  await plugin.init();
  const canvas = plugin.canvas3d!;
  canvas.setProps((p) => ({
    camera: { ...p.camera, mode: 'perspective' },
    multiSample: { ...p.multiSample, mode: 'off' },
    postprocessing: { ...p.postprocessing, antialiasing: { name: 'off', params: {} } },
    renderer: { ...p.renderer, backgroundColor: Color(0x000000) },
  }));
  const rows = readExample('particles/relion-subtomo.star').toString().split('\n');
  const first = rows.findIndex((row) => row.split('\t').length === 9);
  const star = await plugin.builders.data.rawData({
    data: `${rows.slice(0, first + Particles).join('\n')}\n`,
    label: 'star',
  });
  const { list: parsed } = await RelionStarParticlesProvider.parse(plugin, star);
  const targetId = parsed.cell!.obj!.data.targetInfo.keys().next().value!;
  const file = Asset.File(new File([readExample('1crn.cif')], '1crn.cif'));
  const list = await plugin
    .build()
    .to(parsed)
    .apply(ParticleListWithTargets, {
      ...PD.getDefaultValues(ParticleListWithTargets.definition.params!(undefined, plugin)),
      targets: [{ targetId, source: { name: 'file', params: { file, format: 'auto' } } }],
    } as never)
    .commit();
  // the view over the whole list, fixed from here on
  const whole = await add(plugin, list, 'spacefill', 0xffffff, VisualBands.Always, 'auto');
  canvas.requestCameraReset({ durationMs: 0 });
  await settle(plugin);
  const center = Vec3.clone(canvas.boundingSphere.center);
  const radius = canvas.boundingSphere.radius;
  // the view three radii off the center: room for a band wholly before the scene and one wholly past it
  const { position, up } = canvas.camera.state;
  const away = Vec3.normalize(Vec3(), Vec3.sub(Vec3(), position, center));
  const distance = 3 * radius;
  canvas.setProps({ camera: { ...canvas.props.camera, manualReset: true } });
  canvas.camera.setState({ target: center, position: Vec3.scaleAndAdd(Vec3(), center, away, distance), up });
  await plugin.build().delete(whole.ref).commit();
  return { plugin, list, distance, radius };
}

function add(plugin: PluginContext, list: { ref: string }, kind: Kind, color: number, lod: Vec3, pageStore: string) {
  return plugin
    .build()
    .to(list.ref)
    .apply(ParticlesRepresentation3D, {
      type: {
        name: 'target',
        params: { lod: Vec3.clone(lod), pageStore, structure: { type: kind, quality: 'low' } },
      },
      colorTheme: { name: 'uniform', params: { value: color } },
      sizeTheme: { name: 'particle-size', params: { scale: 1, defaultSize: 50 } },
    } as never)
    .commit();
}

let time = now();
/** frames until what they make is made: a level on demand, a store's pages */
async function settle(plugin: PluginContext) {
  const canvas = plugin.canvas3d!;
  for (let k = 0; k < 8; ++k) {
    canvas.commit(true);
    canvas.requestDraw();
    canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
    await canvas.graphics.resources.pending.whenReady();
    await new Promise((resolve) => setTimeout(resolve, 2));
  }
}

/** pixels drawn, those mostly red, those mostly blue; of a viewport of `size` in the frame's corner */
async function count(plugin: PluginContext, size = Size) {
  await settle(plugin);
  const canvas = plugin.canvas3d!;
  const passes = plugin.canvas3dContext!.passes;
  const img = await canvas.graphics.readRenderTarget(passes.draw.drawTarget, 0, 0, size, size);
  let drawn = 0;
  let red = 0;
  let blue = 0;
  const mask = new Uint8Array(img.length / 4);
  for (let i = 0; i < img.length; i += 4) {
    if (img[i] + img[i + 1] + img[i + 2] < 8) continue;
    drawn += 1;
    mask[i / 4] = 1;
    if (img[i] > img[i + 2]) red += 1;
    else blue += 1;
  }
  return { drawn, red, blue, mask };
}

/**
 * Two layers of one kind handing over (`setParticleLayers`' hand-over: `VisualBands.handOver`), red near and blue far:
 * with the boundary past the scene the near layer alone, before it the far layer alone, across it both, as many pixels
 * drawn as by one layer at every distance (no hole). A pixel drawn by both (a double) shows only where a kind draws one
 * fragment a pixel: spacefill's impostors, each layer drawn alone; other kinds' doubles by the mirror (`VisualBands`)
 */
async function handsOver(kind: Kind, pageStore: 'auto' | 'on', unit: LodUnit = 'distance') {
  const { plugin, list, distance, radius } = scene!;
  const layer = (color: number): ParticleLayer => ({
    structure: { type: kind, quality: 'low' },
    colorTheme: { name: 'uniform', params: { value: color } },
    sizeTheme: { name: 'particle-size', params: { scale: 1, defaultSize: 50 } },
  });
  const [first] = await setParticleLayers(plugin, list.ref, { overlays: [{ layer: layer(0xff0000) }], pageStore });
  const one = await count(plugin);
  // a cartoon is thin at this distance: a few dozen pixels
  expect(one.drawn, `${kind} drawn`).toBeGreaterThan(20);

  // by size on screen what those distances are in this view, the overlap as wide at the scene's center
  const k = unit === 'screen' ? getScale(plugin) : 1;
  const width = radius / 2;
  const overlap = unit === 'screen' ? width / distance : width;
  const results: Record<string, Awaited<ReturnType<typeof count>>> = {};
  for (const [name, boundary] of [
    ['past', (distance + radius + width) * k],
    ['across', distance * k],
    ['before', (distance - radius - width) * k],
  ] as const) {
    const layers = [layer(0xff0000), layer(0x0000ff)];
    const refs = await setParticleLayers(plugin, list.ref, {
      handOver: { layers, boundaries: [boundary], overlap, unit },
      pageStore,
    });
    // the first layer the cell before, updated in place (its copies drawn until the new are); the second added
    expect(refs[0]).toBe(first);
    expect(getParticleLayerCells(plugin, list.ref).map((c) => c.transform.ref)).toEqual(refs);
    results[name] = await count(plugin);
    if (name === 'across' && kind === 'spacefill') {
      // each layer alone: a sphere's impostor draws one fragment a pixel, so a pixel both draw alone is one both
      // would draw together (copies over each other in the view aside)
      const spec = { handOver: { layers, boundaries: [boundary], overlap, unit }, pageStore };
      const [near, far] = getParticleLayerBands(spec);
      await setParticleLayers(plugin, list.ref, {
        overlays: [near],
        pageStore,
      });
      const a = (await count(plugin)).mask;
      await setParticleLayers(plugin, list.ref, {
        overlays: [far],
        pageStore,
      });
      const b = (await count(plugin)).mask;
      let both = 0;
      for (let i = 0; i < a.length; ++i) if (a[i] && b[i]) both += 1;
      // a few where copies are over each other (7 of 94 off the store, none on it); both layers whole would be
      // about the smaller one's share (45 here)
      expect(both, `${kind}, page store ${pageStore}: drawn by both layers`).toBeLessThan(one.drawn * 0.1);
    }
  }
  await clearParticleLayers(plugin, list.ref);
  const label = `${kind}, page store ${pageStore}`;
  // no holes: as many pixels as one layer at every distance
  for (const [name, c] of Object.entries(results)) {
    expect(Math.abs(c.drawn - one.drawn), `${label}: ${name} drawn ${c.drawn} of ${one.drawn}`).toBeLessThanOrEqual(
      Math.max(2, one.drawn * 0.01),
    );
  }
  // each layer its band alone
  expect(results.past.blue, `${label}: the far layer past its band`).toBe(0);
  expect(results.before.red, `${label}: the near layer past its band`).toBe(0);
  // both across the boundary
  expect(results.across.red, `${label}: near across`).toBeGreaterThan(one.drawn * 0.1);
  expect(results.across.blue, `${label}: far across`).toBeGreaterThan(one.drawn * 0.1);
}

/** the Å a CSS pixel covers per Å from the camera plane, of the scene's canvas (`VisualBands.toScreen`) */
function getScale(plugin: PluginContext) {
  const canvas = plugin.canvas3d!;
  return VisualBands.toScreen(1, canvas.camera.state.fov, Size / canvas.graphics.pixelRatio);
}

/** the scene's canvas in an orthographic view meanwhile */
async function inOrthographic(work: () => Promise<void>) {
  const canvas = scene!.plugin.canvas3d!;
  const mode = (m: 'orthographic' | 'perspective') =>
    canvas.setProps((p) => ({ camera: { ...p.camera, mode: m, manualReset: true } }));
  mode('orthographic');
  try {
    await work();
  } finally {
    mode('perspective');
  }
}

const spacefillLayer = (color: number): ParticleLayer => ({
  structure: { type: 'spacefill', quality: 'low' },
  colorTheme: { name: 'uniform', params: { value: color } },
  sizeTheme: { name: 'particle-size', params: { scale: 1, defaultSize: 50 } },
});

/** red near and blue far spacefill handing over by size on screen at `boundary` radii from the camera, a narrow overlap */
async function showScreenHandOver(boundary: number, pageStore: 'auto' | 'on') {
  const { plugin, list, radius } = scene!;
  const layers = [spacefillLayer(0xff0000), spacefillLayer(0x0000ff)];
  const boundaries = [boundary * radius * getScale(plugin)];
  return setParticleLayers(plugin, list.ref, {
    handOver: { layers, boundaries, overlap: 0.1, unit: 'screen' },
    pageStore,
  });
}

/**
 * An image twice the canvas's size and rays through it show and pick the canvas's layers, not those of their own view:
 * the scene two to four radii off, handing over at 1.7, all of it the far layer; the image's own pixels half as large
 * would have most of it the near one
 */
async function followsCanvas(pageStore: 'auto' | 'on') {
  const { plugin, list } = scene!;
  const canvas = plugin.canvas3d!;
  const refs = await showScreenHandOver(1.7, pageStore);
  const drawn = await count(plugin);
  expect(drawn.red).toBe(0);
  expect(drawn.blue).toBeGreaterThan(20);

  const pass = canvas.getImagePass({
    ...defaultImagePassParams(),
    postprocessing: canvas.props.postprocessing,
    multiSample: { ...canvas.props.multiSample, mode: 'off' },
  });
  // whole, and as tiles (each its part of the frame's camera)
  for (const maxTargetSize of [undefined, Size + 32]) {
    const { data } = await plugin.runTask(
      Task.create('image', (runtime) => pass.getPixels(runtime, Size * 2, Size * 2, { maxTargetSize })),
    );
    let red = 0;
    let blue = 0;
    for (let i = 0; i < data.length; i += 4) {
      if (data[i] + data[i + 1] + data[i + 2] < 8 || data[i + 3] === 0) continue;
      if (data[i] > data[i + 2]) red += 1;
      else blue += 1;
    }
    expect(red, 'the near layer in the image').toBe(0);
    expect(blue, 'the far layer in the image').toBeGreaterThan(drawn.blue * 2);
  }

  const far = getObjectIds(plugin, refs[1]);
  let picked = 0;
  const step = Math.max(1, Math.floor(drawn.drawn / 12));
  for (let i = 0, n = 0; i < drawn.mask.length; ++i) {
    if (!drawn.mask[i] || n++ % step !== 0) continue;
    // the mask's rows as the viewport's
    const ray = canvas.camera.getRay(Ray3D(), (i % Size) + 0.5, Math.floor(i / Size) + 0.5);
    const pick = await canvas.asyncIdentify(ray)?.wait();
    if (!pick) continue;
    picked += 1;
    expect(far, 'the picked object').toContain(pick.id.objectId);
  }
  expect(picked, 'rays that pick').toBeGreaterThan(2);
  await clearParticleLayers(plugin, list.ref);
}

/** the ids of the objects a layer draws */
function getObjectIds(plugin: PluginContext, ref: string) {
  const { repr } = plugin.state.data.cells.get(ref)!.obj!.data as { repr: { renderObjects: GraphicsRenderObject[] } };
  return repr.renderObjects.map((o) => o.id);
}

/**
 * Rays through a wide view with the scene toward its corner, all of it the near layer, pick that layer: along such a
 * ray the scene is far enough for the other one, whose distances are from the camera's plane as the drawn ones are
 */
async function picksOffAxis(pageStore: 'auto' | 'on', unit: LodUnit) {
  const { plugin, list, distance, radius } = scene!;
  const canvas = plugin.canvas3d!;
  const { camera } = canvas;
  const { fov, radius: sceneRadius, radiusMax } = camera.state;
  const position = Vec3.clone(camera.state.position);
  const target = Vec3.clone(camera.state.target);
  const along = Vec3.normalize(Vec3(), Vec3.sub(Vec3(), target, position));
  const right = Vec3.normalize(Vec3(), Vec3.cross(Vec3(), along, camera.state.up));
  const aside = Vec3.add(Vec3(), right, Vec3.cross(Vec3(), right, along));
  Vec3.scale(aside, aside, distance * 0.6);
  camera.setState(
    {
      position: Vec3.add(Vec3(), position, aside),
      target: Vec3.add(Vec3(), target, aside),
      fov: Math.PI / 2,
      radius: radius * 4,
      radiusMax: radius * 4,
    },
    0,
  );
  try {
    const k = unit === 'screen' ? getScale(plugin) : 1;
    const refs = await setParticleLayers(plugin, list.ref, {
      handOver: {
        layers: [spacefillLayer(0xff0000), spacefillLayer(0x0000ff)],
        boundaries: [4.2 * radius * k],
        overlap: unit === 'screen' ? 0.1 : 0.42 * radius,
        unit,
      },
      pageStore,
    });
    const drawn = await count(plugin);
    expect([drawn.red > 20, drawn.blue]).toEqual([true, 0]);
    const near = getObjectIds(plugin, refs[0]);
    const step = Math.max(1, Math.floor(drawn.drawn / 20));
    let rays = 0;
    let picked = 0;
    for (let i = 0, n = 0; i < drawn.mask.length; ++i) {
      if (!drawn.mask[i] || n++ % step !== 0) continue;
      rays += 1;
      const ray = camera.getRay(Ray3D(), (i % Size) + 0.5, Math.floor(i / Size) + 0.5);
      const pick = await canvas.asyncIdentify(ray)?.wait();
      if (!pick) continue;
      picked += 1;
      expect(near, 'the picked object').toContain(pick.id.objectId);
    }
    // some miss at the spheres' outlines, as many without a range
    expect(picked, `rays that pick, of ${rays}`).toBeGreaterThan(rays / 2);
    await clearParticleLayers(plugin, list.ref);
  } finally {
    camera.setState({ position, target, fov, radius: sceneRadius, radiusMax }, 0);
  }
}

/**
 * The centers of the invariant spheres of the list's layers' objects as the shaders read them (a merged one's by its
 * segments, `tSegment`'s first texel each; another's `uInvariantBoundingSphere`, its CPU culls' sphere the same): the
 * point a copy's fade by its distance and its level are taken at, one for every kind of a target
 */
function getCenters(plugin: PluginContext, list: string) {
  const centers: number[][] = [];
  for (const cell of plugin.state.data.cells.values()) {
    if (cell.transform.parent !== list || !cell.transform.tags?.includes('particle-layers')) continue;
    const objects = (cell.obj!.data as { repr: { renderObjects: GraphicsRenderObject[] } }).repr.renderObjects;
    for (const o of objects) {
      const v = o.values as {
        dSegmented?: { ref: { value: boolean } };
        tSegment?: { ref: { value: { array: Float32Array } } };
        invariantBoundingSphere: { ref: { value: { center: ArrayLike<number> } } };
        uInvariantBoundingSphere: { ref: { value: ArrayLike<number> } };
      };
      if (v.dSegmented?.ref.value && v.tSegment) {
        const a = v.tSegment.ref.value.array;
        for (let k = 0; k + 3 < a.length; k += SegmentTexels * 4)
          if (a[k + 3] > 0) centers.push([a[k], a[k + 1], a[k + 2]]);
      } else if ((o.values as { instanceCount: { ref: { value: number } } }).instanceCount.ref.value > 0) {
        const u = Array.from(v.uInvariantBoundingSphere.ref.value).slice(0, 3);
        for (let k = 0; k < 3; ++k) expect(u[k]).toBeCloseTo(v.invariantBoundingSphere.ref.value.center[k], 3);
        centers.push(u);
      }
    }
  }
  return centers;
}

/** every center the first's (a merged object's in 32 bits, another's in 64) */
function expectOneCenter(centers: number[][]) {
  for (const c of centers) for (let k = 0; k < 3; ++k) expect(c[k]).toBeCloseTo(centers[0][k], 3);
}

/**
 * Two layers of different kinds handing over across the scene (`handOver`, a narrow overlap: the most a copy spans),
 * red `near` and blue `far`, their fade by `lodFadeBy`: the pixels both kinds' shapes cover (each layer drawn whole
 * alone) that the hand-over leaves undrawn, and how many such pixels there are
 */
async function meets(near: Kind, far: Kind, pageStore: 'auto' | 'on', lodFadeBy: 'instance' | 'fragment') {
  const { plugin, list, distance, radius } = scene!;
  const layer = (type: Kind, color: number): ParticleLayer => ({
    structure: { type, quality: 'low' },
    params: { lodFadeBy },
    colorTheme: { name: 'uniform', params: { value: color } },
    sizeTheme: { name: 'particle-size', params: { scale: 1, defaultSize: 50 } },
  });
  await setParticleLayers(plugin, list.ref, { overlays: [{ layer: layer(near, 0xff0000) }], pageStore });
  const a = (await count(plugin)).mask;
  await setParticleLayers(plugin, list.ref, { overlays: [{ layer: layer(far, 0x0000ff) }], pageStore });
  const b = (await count(plugin)).mask;
  const layers = [layer(near, 0xff0000), layer(far, 0x0000ff)];
  await setParticleLayers(plugin, list.ref, {
    handOver: { layers, boundaries: [distance], overlap: radius * 0.02 },
    pageStore,
  });
  const drawn = await count(plugin);
  const centers = getCenters(plugin, list.ref);
  await clearParticleLayers(plugin, list.ref);
  let shared = 0;
  let holes = 0;
  for (let i = 0; i < a.length; ++i) {
    if (!a[i] || !b[i]) continue;
    shared += 1;
    if (!drawn.mask[i]) holes += 1;
  }
  return { shared, holes, red: drawn.red, blue: drawn.blue, centers };
}

describe.skipIf(!WebGPU.module)("a particle list's layers handing over by distance on WebGPU", () => {
  beforeAll(async () => {
    scene = await createScene(await createWebGPUPlugin(getSpec(), { width: Size, height: Size }));
  }, 60_000);
  afterAll(() => {
    scene?.plugin.dispose();
    scene = undefined;
  });

  it('colors all layers by the levels given once, then by their theme', async () => {
    const { plugin, list, distance, radius } = scene!;
    const canvas = plugin.canvas3d!;
    const k = getScale(plugin);
    const getSpecOf = (theme: number, until: number): ParticleLayersSpec => ({
      handOver: {
        layers: (['spacefill', 'gaussian-surface'] as const).map((type) => {
          const l = spacefillLayer(theme);
          return { ...l, structure: { ...l.structure, type } };
        }),
        boundaries: [distance * k],
        overlap: 0.1,
        unit: 'screen',
      },
      colorLevels: { levels: [{ coloring: 'element', until, carbonColor: 'element' }], overlap: 0 },
    });
    // a layer alone (`index`), or both handing over: the pixels off between two themes, of those drawn
    const themesDiffer = async (until: number, index?: number) => {
      const images: ArrayLike<number>[] = [];
      let drawn = 0;
      for (const theme of [0xff0000, 0x0000ff]) {
        const { handOver, colorLevels } = getSpecOf(theme, until);
        const layer = index !== undefined ? handOver!.layers[index] : undefined;
        await setParticleLayers(
          plugin,
          list.ref,
          layer ? { overlays: [{ layer }], colorLevels } : { handOver, colorLevels },
        );
        drawn = (await count(plugin)).drawn;
        const target = plugin.canvas3dContext!.passes.draw.drawTarget;
        images.push(await canvas.graphics.readRenderTarget(target, 0, 0, Size, Size));
      }
      expect(drawn).toBeGreaterThan(20);
      let off = 0;
      const [a, b] = images;
      for (let i = 0; i < a.length; i += 4)
        if (Math.abs(a[i] - b[i]) > 8 || Math.abs(a[i + 2] - b[i + 2]) > 8) off += 1;
      return off / drawn;
    };
    const past = (distance + 2 * radius) * k;
    for (const index of [0, 1, undefined]) {
      // the level's colors whatever the theme's; past its end the theme's
      expect(await themesDiffer(past, index)).toBe(0);
      expect(await themesDiffer((distance - 2 * radius) * k, index)).toBeGreaterThan(0.9);
    }
    const spec = getSpecOf(0xff0000, past);
    for (const layer of spec.handOver!.layers) {
      expect(getParticleLayerColors(spec, layer, distance * k)[0]).toEqual({ coloring: 'element', share: 1 });
    }
    await clearParticleLayers(plugin, list.ref);
  });

  it('hands spacefill over, each pixel by one layer, off the store', { timeout: 60_000 }, async () => {
    await handsOver('spacefill', 'auto');
  });

  it('hands spacefill over by size on screen, off the store', { timeout: 60_000 }, async () => {
    await handsOver('spacefill', 'auto', 'screen');
  });

  for (const pageStore of ['auto', 'on'] as const) {
    const where = `${pageStore === 'on' ? 'on' : 'off'} the store`;
    for (const kind of ['spacefill', 'cartoon', 'gaussian-surface'] as const) {
      it(`hands ${kind} over by size on screen, in both views alike, ${where}`, {
        tags: ['medium'],
        timeout: 120_000,
      }, async () => {
        if (kind !== 'spacefill' || pageStore === 'on') await handsOver(kind, pageStore, 'screen');
        // at the same distances from the same camera (its frame is at them the perspective one's)
        await inOrthographic(() => handsOver(kind, pageStore, 'screen'));
      });
    }

    it(`shows the canvas's layers in an image and to a ray, ${where}`, {
      tags: ['medium'],
      timeout: 120_000,
    }, async () => {
      await followsCanvas(pageStore);
    });

    it(`hands over nearer by a wider field of view, ${where}`, { tags: ['medium'], timeout: 120_000 }, async () => {
      const { plugin, list } = scene!;
      const { camera } = plugin.canvas3d!;
      const { fov } = camera.state;
      await showScreenHandOver(5, pageStore);
      const narrow = await count(plugin);
      expect([narrow.red > 20, narrow.blue]).toEqual([true, 0]);
      // a pixel covers three times as much: at 5 / 3 radii, nearer than the scene
      camera.setState({ fov: 2 * Math.atan(3 * Math.tan(fov / 2)) }, 0);
      const wide = await count(plugin);
      camera.setState({ fov }, 0);
      expect([wide.red, wide.blue > 0]).toEqual([0, true]);
      await clearParticleLayers(plugin, list.ref);
    });
  }

  for (const pageStore of ['auto', 'on'] as const) {
    const where = `${pageStore === 'on' ? 'on' : 'off'} the store`;

    it(`hands over by the canvas's new height with the camera still, ${where}`, {
      tags: ['medium'],
      timeout: 120_000,
    }, async () => {
      const { plugin, list } = scene!;
      const canvas = plugin.canvas3d!;
      await showScreenHandOver(6, pageStore);
      const whole = await count(plugin);
      expect([whole.red > 20, whole.blue]).toEqual([true, 0]);
      // a quarter as high, the frustum as it was: a pixel covers four times as much, at 1.5 radii, before the scene
      const s = Size / 4;
      canvas.setProps({ viewport: { name: 'static-frame', params: { x: 0, y: 0, width: s, height: s } } });
      const small = await count(plugin, s);
      canvas.setProps({ viewport: { name: 'canvas', params: {} } });
      const back = await count(plugin);
      await clearParticleLayers(plugin, list.ref);
      expect([small.red, small.blue > 0]).toEqual([0, true]);
      expect([back.red, back.blue]).toEqual([whole.red, 0]);
    });

    for (const unit of ['distance', 'screen'] as const) {
      it(`picks along a ray off the view's axis what is drawn, by ${unit}, ${where}`, {
        tags: ['medium'],
        timeout: 120_000,
      }, async () => {
        await picksOffAxis(pageStore, unit);
      });
    }

    it(`draws a range by distance of an overlap below 0 as of none, ${where}`, {
      tags: ['medium'],
      timeout: 120_000,
    }, async () => {
      const { plugin, list, radius } = scene!;
      const drawn: number[] = [];
      for (const overlap of [0, -1]) {
        const lod = Vec3.create(radius, 6 * radius, overlap);
        await setParticleLayers(plugin, list.ref, { overlays: [{ layer: spacefillLayer(0xff0000), lod }], pageStore });
        drawn.push((await count(plugin)).drawn);
      }
      await clearParticleLayers(plugin, list.ref);
      expect(drawn[0]).toBeGreaterThan(20);
      expect(drawn[1]).toBe(drawn[0]);
    });
  }

  for (const kind of ['cartoon', 'gaussian-surface', 'blob-surface', 'molecular-surface'] as const) {
    it(`hands ${kind} over, no pixel left out, off the store`, {
      tags: ['medium'],
      timeout: 120_000,
    }, async () => {
      await handsOver(kind, 'auto');
    });
  }

  // by each fragment's distance a copy's cartoon and its surface split the overlap differently per pixel (5 of 35 here
  // left undrawn); by the copy's every pixel is drawn by one
  for (const pageStore of ['auto', 'on'] as const) {
    for (const [near, far] of [
      ['cartoon', 'gaussian-surface'],
      ['spacefill', 'gaussian-surface'],
      ['spacefill', 'cartoon'],
    ] as const) {
      it(`hands ${near} over to ${far} by the copy, no pixel left out, ${pageStore === 'on' ? 'on' : 'off'} the store`, {
        tags: ['medium'],
        timeout: 120_000,
      }, async () => {
        const r = await meets(near, far, pageStore, 'instance');
        // one target: every object's center the same (each kind's own geometry's lies elsewhere)
        expect(r.centers.length, 'objects').toBeGreaterThan(1);
        expectOneCenter(r.centers);
        expect(r.shared, 'pixels both kinds cover').toBeGreaterThan(10);
        expect(r.holes, `${near} to ${far}: of ${r.shared} left undrawn`).toBe(0);
        expect(r.red, 'near drawn').toBeGreaterThan(0);
        expect(r.blue, 'far drawn').toBeGreaterThan(0);
      });
    }
  }

  // the scenes above have holes to close: by each fragment's distance they show
  for (const pageStore of ['auto', 'on'] as const) {
    it(`leaves pixels of a cartoon handing over to a surface undrawn by the fragment, ${pageStore === 'on' ? 'on' : 'off'} the store`, {
      tags: ['medium'],
      timeout: 120_000,
    }, async () => {
      const r = await meets('cartoon', 'gaussian-surface', pageStore, 'fragment');
      expect(r.holes).toBeGreaterThan(0);
    });
  }

  for (const kind of ['spacefill', 'cartoon', 'gaussian-surface', 'blob-surface', 'molecular-surface'] as const) {
    const what = kind === 'spacefill' ? 'each pixel by one layer' : 'no pixel left out';
    it(`hands ${kind} over, ${what}, on the store`, {
      tags: ['medium'],
      timeout: 120_000,
    }, async () => {
      await handsOver(kind, 'on');
    });
  }
});

describe.skipIf(!glModule)("a particle list's layers of different kinds handing over on WebGL", () => {
  beforeAll(async () => {
    scene = await createScene(
      new HeadlessPluginContext({ gl: glModule! }, getSpec(), { width: Size, height: Size }, {}),
    );
  }, 60_000);
  afterAll(() => {
    scene?.plugin.dispose();
    scene = undefined;
  });

  for (const [near, far] of [
    ['cartoon', 'gaussian-surface'],
    ['spacefill', 'gaussian-surface'],
  ] as const) {
    it(`hands ${near} over to ${far} by the copy, no pixel left out`, {
      tags: ['medium'],
      timeout: 120_000,
    }, async () => {
      const r = await meets(near, far, 'auto', 'instance');
      expectOneCenter(r.centers);
      expect(r.shared, 'pixels both kinds cover').toBeGreaterThan(10);
      expect(r.holes, `${near} to ${far}: of ${r.shared} left undrawn`).toBe(0);
      expect(r.red, 'near drawn').toBeGreaterThan(0);
      expect(r.blue, 'far drawn').toBeGreaterThan(0);
    });
  }

  it('hands spacefill over by size on screen, in both views alike', {
    tags: ['medium'],
    timeout: 120_000,
  }, async () => {
    await handsOver('spacefill', 'auto', 'screen');
    await inOrthographic(() => handsOver('spacefill', 'auto', 'screen'));
  });

  it('leaves pixels of a cartoon handing over to a surface undrawn by the fragment', {
    tags: ['medium'],
    timeout: 120_000,
  }, async () => {
    const r = await meets('cartoon', 'gaussian-surface', 'auto', 'fragment');
    expect(r.holes).toBeGreaterThan(0);
  });
});
