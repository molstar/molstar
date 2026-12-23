/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { readFileSync } from 'node:fs';
import { createRequire } from 'node:module';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { Asset } from '@molstar/core/util/assets';
import { Color } from '@molstar/core/util/color';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { VisualBands } from '@molstar/graphics/repr/visual-bands';
import type { PluginContext } from '@molstar/engine/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { ParticlesRegistry } from '@molstar/engine/particles-registry';
import {
  clearParticleLayers,
  getParticleLayerCells,
  getParticleLayerBands,
  type ParticleLayer,
  setParticleLayers,
} from '@molstar/engine/state/helpers/particle-layers';
import { RelionStarParticlesProvider } from '@molstar/engine/state/formats/particles/star';
import { ParticleListWithTargets } from '@molstar/engine/state/transforms/particles/ops';
import { ParticlesRepresentation3D } from '@molstar/engine/state/transforms/particles/representation';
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

/** pixels drawn, those mostly red, those mostly blue */
async function count(plugin: PluginContext) {
  await settle(plugin);
  const canvas = plugin.canvas3d!;
  const passes = plugin.canvas3dContext!.passes;
  const img = await canvas.graphics.readRenderTarget(passes.draw.drawTarget, 0, 0, Size, Size);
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
async function handsOver(kind: Kind, pageStore: 'auto' | 'on') {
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

  const overlap = radius / 2;
  const results: Record<string, Awaited<ReturnType<typeof count>>> = {};
  for (const [name, boundary] of [
    ['past', distance + radius + overlap],
    ['across', distance],
    ['before', distance - radius - overlap],
  ] as const) {
    const layers = [layer(0xff0000), layer(0x0000ff)];
    const refs = await setParticleLayers(plugin, list.ref, {
      handOver: { layers, boundaries: [boundary], overlap },
      pageStore,
    });
    // the first layer the cell before, updated in place (its copies drawn until the new are); the second added
    expect(refs[0]).toBe(first);
    expect(getParticleLayerCells(plugin, list.ref).map((c) => c.transform.ref)).toEqual(refs);
    results[name] = await count(plugin);
    if (name === 'across' && kind === 'spacefill') {
      // each layer alone: a sphere's impostor draws one fragment a pixel, so a pixel both draw alone is one both
      // would draw together (copies over each other in the view aside)
      const spec = { handOver: { layers, boundaries: [boundary], overlap }, pageStore };
      const [near, far] = getParticleLayerBands(spec);
      await setParticleLayers(plugin, list.ref, {
        overlays: [near].map((b) => ({ layer: b.layer, lod: b.lod })),
        pageStore,
      });
      const a = (await count(plugin)).mask;
      await setParticleLayers(plugin, list.ref, {
        overlays: [far].map((b) => ({ layer: b.layer, lod: b.lod })),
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

  it('hands spacefill over, each pixel by one layer, off the store', { timeout: 60_000 }, async () => {
    await handsOver('spacefill', 'auto');
  });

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

  it('leaves pixels of a cartoon handing over to a surface undrawn by the fragment', {
    tags: ['medium'],
    timeout: 120_000,
  }, async () => {
    const r = await meets('cartoon', 'gaussian-surface', 'auto', 'fragment');
    expect(r.holes).toBeGreaterThan(0);
  });
});
