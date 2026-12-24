/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// @module-tag medium

import { readFileSync } from 'node:fs';
import { createRequire } from 'node:module';
import { describe, expect, it } from 'vitest';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { Asset } from '@molstar/core/util/assets';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { LodFadeBy } from '@molstar/graphics/gl/lod-pixels';
import { type GraphicsRenderObject, isMergedRenderObject } from '@molstar/graphics/gl/render-object';
import { Particle, type ParticleList } from '@molstar/model/model/particles/particle-list';
import { CustomProperties } from '@molstar/model/model/custom-property';
import { PluginStateTransform, PluginStateObject as SO } from '@molstar/engine/state/objects';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { ParticlesRegistry } from '@molstar/engine/particles-registry';
import { ParticleListWithTargets } from '@molstar/engine/state/transforms/particles/ops';
import { ParticlesRepresentation3D } from '@molstar/engine/state/transforms/particles/representation';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { defaultImagePassParams } from '@molstar/engine-headless/screenshot';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const readExample = (name: string) => readFileSync(new URL(`../../../../../data/examples/${name}`, import.meta.url));

const require = createRequire(import.meta.url);
let glModule: typeof import('gl') | undefined;
try {
  glModule = require('gl') as typeof import('gl');
  if (!glModule(1, 1)) glModule = undefined;
} catch {
  glModule = undefined;
}

const Size = 128;

/**
 * Two particles at the origin, each of its own target (1 and 2, crambin both): two targets' objects, which merge
 * (`mergeRenderObjectsByType`: two or more), their copies drawn over each other, or the second's `away` (out of view)
 */
function createList(away = false): ParticleList {
  return {
    label: 'two',
    count: 2,
    targets: Int32Array.of(1, 2),
    targetInfo: new Map([
      [1, { name: 'one' }],
      [2, { name: 'two' }],
    ]),
    coordinates: Float32Array.of(0, 0, 0, away ? 1e5 : 0, 0, 0),
    rotations: Float32Array.of(0, 0, 0, 1, 0, 0, 0, 1),
    getParticleLabel: (i) => `particle ${i}`,
    sourceData: { kind: 'test', name: 'test', data: {} },
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
  };
}

const ListOf = PluginStateTransform.BuiltIn({
  name: 'test-level-bands-target-list-of',
  from: SO.Root,
  to: SO.Particle.List,
  params: { list: PD.Value<ParticleList>(undefined as never, { isHidden: true }) },
})({
  apply: ({ params }) => new SO.Particle.List(params.list, { label: 'two' }),
});

/** a plane through the particles, what is before it clipped */
const Cut = {
  variant: 'pixel',
  objects: [
    {
      type: 'plane',
      invert: false,
      position: Vec3.create(0, 0, 0),
      rotation: { axis: Vec3.create(1, 0, 0), angle: 90 },
      scale: Vec3.create(1, 1, 1),
      transform: Mat4.identity(),
    },
  ],
};

type Drawn = 'webgl' | 'cpu' | 'gpu';

/**
 * The level of each pixel of `data` (RGBA) by the levels' debug tint (`RendererProps.debugLevels`: its hue from red for
 * level 0 to blue for level 5), -1 where none reads (the background, an edge's shading)
 */
function getTintLevels(data: ArrayLike<number>) {
  const levels = new Int8Array(data.length / 4).fill(-1);
  for (let k = 0; k < data.length; k += 4) {
    const [r, g, b] = [data[k] / 255, data[k + 1] / 255, data[k + 2] / 255];
    const hi = Math.max(r, g, b);
    const d = hi - Math.min(r, g, b);
    if (hi < 0.15 || d < 0.5 * hi) continue;
    let h = hi === r ? ((g - b) / d) % 6 : hi === g ? (b - r) / d + 2 : (r - g) / d + 4;
    h = (h < 0 ? h + 6 : h) / 6;
    if (h > 0.75) continue;
    levels[k / 4] = Math.min(5, Math.round((h / (2 / 3)) * 5));
  }
  return levels;
}

/** The pixels of each level (0 to 5) by the debug tint */
function countLevels(data: ArrayLike<number>) {
  const counts = [0, 0, 0, 0, 0, 0];
  for (const l of getTintLevels(data)) if (l >= 0) counts[l]++;
  return counts;
}

/**
 * One particle's copy of the first of `targets` (files) as a blob surface target with levels (a mesh of their
 * ranges), drawn as merged objects off the page store (`drawn`: on WebGL, or on WebGPU culled on the CPU or by the
 * cell cull) with a band `lodFadeBy`, seen tilted from each of `distances` (Å from the copy): the pixels of each level.
 * The second target's copy out of view where it is another. `cut`: its near half clipped away, seen from there, its cut
 * filled (`solidInterior`), in its colors
 */
async function drawTarget(
  drawn: Drawn,
  lodFadeBy: LodFadeBy,
  distances: readonly number[],
  { targets = ['1crn.cif', '1crn.cif'], cut = false }: { targets?: readonly string[]; cut?: boolean } = {},
) {
  const spec = DefaultPluginSpec();
  const imagePass = defaultImagePassParams();
  const fullSpec = { ...spec, registry: [...(spec.registry ?? []), ...ParticlesRegistry] };
  const plugin =
    drawn === 'webgl'
      ? await HeadlessPluginContext.create(
          { gl: glModule! },
          fullSpec,
          { width: Size, height: Size },
          { backend: 'webgl', imagePass: { ...imagePass, multiSample: { ...imagePass.multiSample!, mode: 'off' } } },
        )
      : await createWebGPUPlugin(fullSpec, { width: Size, height: Size });
  try {
    await plugin.init();
    const canvas = plugin.canvas3d!;
    canvas.setProps({
      camera: { ...canvas.props.camera, mode: 'perspective', manualReset: true },
      cameraFog: { name: 'off', params: {} },
      multiSample: { ...canvas.props.multiSample, mode: 'off' },
      postprocessing: { occlusion: { name: 'off', params: {} }, outline: { name: 'off', params: {} } },
      renderer: { ...canvas.props.renderer, debugLevels: !cut, gpuCulling: drawn === 'gpu' },
    } as never);
    plugin.renderer.imagePass.setProps({ multiSample: { ...imagePass.multiSample!, mode: 'off' } });
    const list = await plugin
      .build()
      .toRoot()
      .apply(ListOf, { list: createList(targets[0] !== targets[1]) })
      .commit();
    const particles = list.cell!.obj!.data;
    const files = targets.map((name) => Asset.File(new File([readExample(name)], name)));
    const structure = {
      type: 'blob-surface',
      tryUseGpu: false,
      quality: 'custom',
      resolution: 1,
      blobSize: 8,
      lodTolerance: 2,
      lodFade: 0.02,
      solidInterior: cut,
    };
    const repr = await plugin
      .build()
      .to(list)
      .apply(ParticleListWithTargets, {
        ...PD.getDefaultValues(ParticleListWithTargets.definition.params!(undefined, plugin)),
        targets: files.map((file, i) => ({
          targetId: i + 1,
          source: { name: 'file', params: { file, format: 'auto' } },
        })),
      } as never)
      .apply(ParticlesRepresentation3D, {
        type: { name: 'target', params: { lodFadeBy, structure, ...(cut ? { clip: Cut } : {}) } },
        sizeTheme: { name: 'particle-size', params: { scale: 1, defaultSize: 50 } },
      } as never)
      .commit();
    const image = async () => Array.from((await plugin.getImageRaw({ width: Size, height: Size })).data);
    await image();
    const objects = repr.cell!.obj!.data.repr.renderObjects as GraphicsRenderObject[];
    const merged = objects.filter((o) => isMergedRenderObject(o)).length;
    const center = Particle.position(Vec3(), Particle.Location(particles, 0));
    const images: number[][] = [];
    for (const d of distances) {
      // from the side and above: the copy's near part closer by its size than its far part
      const position = Vec3.add(Vec3(), center, cut ? Vec3.create(0, 0, d) : Vec3.create(0, -d * 0.8, d * 0.6));
      canvas.camera.setState(
        {
          target: center,
          position,
          up: cut ? Vec3.create(0, 1, 0) : Vec3.create(0, 0, 1),
          fov: Math.PI / 4,
          radius: 40,
          radiusMax: 40,
        },
        0,
      );
      for (let i = 0; i < 3; ++i) await image();
      images.push(await image());
    }
    expect(canvas.graphics.takeErrors?.() ?? []).toEqual([]);
    return { images, counts: images.map(countLevels), merged };
  } finally {
    plugin.dispose();
  }
}

/** a larger target than crambin, its far level's start further */
const Larger = '1cbs_updated.cif';

const OwnDistances = [390, 570, 600, 640, 720, 760, 800];

const Distances = [150, 165, 175, 185, 195, 205, 215, 230, 300, 360, 400];

/**
 * By the instance a copy at one level at every view; by its fragments' distance a view where the copy's near part is
 * at one level and its far part at the next (the boundary through it), each a good share of its pixels
 */
async function expectByFragment(drawn: Drawn) {
  const instance = await drawTarget(drawn, 'instance', Distances);
  const fragment = await drawTarget(drawn, 'fragment', Distances);
  // merged objects (the two targets' copies), off the page store
  expect(instance.merged).toBeGreaterThan(0);
  expect(fragment.merged).toBeGreaterThan(0);
  /** the levels of a view's pixels each at least `share` of them */
  const levelsOver = (counts: number[], share: number) => {
    const total = counts.reduce((a, b) => a + b, 0);
    return counts.filter((n) => n > share * total).length;
  };
  // a view whose boundary goes through the copy: by the instance at one level (none of another's pixels but a few),
  // by its fragments' distance its near part at one, its far part at the next
  const split = Distances.findIndex(
    (_, v) =>
      levelsOver(instance.counts[v], 0.02) === 1 &&
      levelsOver(fragment.counts[v], 0.15) === 2 &&
      fragment.counts[v].reduce((a, b) => a + b, 0) > 100,
  );
  expect(
    split,
    `${JSON.stringify(instance.counts)} by instance, ${JSON.stringify(fragment.counts)} by fragment`,
  ).toBeGreaterThanOrEqual(0);
}

/**
 * A copy's fragments in its own target's ranges of the levels: the same pixels at each level merged with a smaller
 * target, whose far level starts nearer, as merged with its own twin (the object's ranges are all its members'
 * together, from the smallest's)
 */
async function expectOwnRanges(drawn: Drawn) {
  const twin = await drawTarget(drawn, 'fragment', OwnDistances, { targets: [Larger, Larger] });
  const other = await drawTarget(drawn, 'fragment', OwnDistances, { targets: [Larger, '1crn.cif'] });
  const small = await drawTarget(drawn, 'fragment', OwnDistances);
  expect([twin.merged > 0, other.merged > 0]).toEqual([true, true]);
  // a view past the smaller one's start of the far level and before its own: there the object's range is another
  expect(OwnDistances.some((_, v) => small.counts[v][3] > 0 && twin.counts[v][3] === 0)).toBe(true);
  // levels of both sides of a boundary are seen
  expect(twin.counts.filter((c) => c.filter((n) => n > 2).length > 1).length).toBeGreaterThan(0);
  // (compared as text: a difference of arrays this long is slow to print)
  other.images.forEach((image, v) => {
    const same = getTintLevels(image).join() === getTintLevels(twin.images[v]).join();
    expect(`${OwnDistances[v]} ${same}: ${other.counts[v]}`).toBe(`${OwnDistances[v]} true: ${twin.counts[v]}`);
  });
}

const CutDistances = [155, 160, 195, 300, 310, 340];

/** the pixels of the color most of an image but its background (its corner's) is of */
function countMostColor(image: ArrayLike<number>) {
  const counts = new Map<number, number>();
  const color = (i: number) => (image[i] << 16) | (image[i + 1] << 8) | image[i + 2];
  for (let i = 0; i < image.length; i += 4) {
    if (color(i) !== color(0)) counts.set(color(i), (counts.get(color(i)) ?? 0) + 1);
  }
  return Math.max(0, ...counts.values());
}

/**
 * The cut of a copy a band goes through filled by its fragments' distance as by the instance: a cap's pixels all of
 * one color (one normal), as many but for the levels' shapes
 */
async function expectCutFilled(drawn: Drawn) {
  const instance = await drawTarget(drawn, 'instance', CutDistances, { cut: true });
  const fragment = await drawTarget(drawn, 'fragment', CutDistances, { cut: true });
  expect([instance.merged > 0, fragment.merged > 0]).toEqual([true, true]);
  CutDistances.forEach((d, v) => {
    const whole = countMostColor(instance.images[v]);
    expect(whole).toBeGreaterThan(40);
    expect(countMostColor(fragment.images[v]) / whole, `at ${d}`).toBeGreaterThan(0.9);
  });
}

describe.skipIf(!WebGPU.module)("a merged particle target's level band by part off the store on WebGPU", () => {
  for (const drawn of ['cpu', 'gpu'] as const) {
    it(`splits a copy's pixels at a boundary by fragment, not by instance (${drawn} cull)`, { timeout: 120_000 }, () =>
      expectByFragment(drawn),
    );
    it(`takes a band in the target's own ranges (${drawn} cull)`, { timeout: 120_000 }, () => expectOwnRanges(drawn));
    it(`fills the cut of a copy the boundary goes through (${drawn} cull)`, { timeout: 120_000 }, () =>
      expectCutFilled(drawn),
    );
  }
});

describe("a merged particle target's level band by part off the store on WebGL", () => {
  (glModule ? it : it.skip)(
    "splits a copy's pixels at a boundary by fragment, not by instance",
    { timeout: 120_000 },
    () => expectByFragment('webgl'),
  );
  (glModule ? it : it.skip)("takes a band in the target's own ranges", { timeout: 120_000 }, () =>
    expectOwnRanges('webgl'),
  );
  (glModule ? it : it.skip)('fills the cut of a copy the boundary goes through', { timeout: 120_000 }, () =>
    expectCutFilled('webgl'),
  );
});
