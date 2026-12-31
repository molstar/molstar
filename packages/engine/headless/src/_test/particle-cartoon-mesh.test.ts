/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { createRequire } from 'node:module';
import { describe, expect, it } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { defaultImagePassParams } from '@molstar/engine-headless/screenshot';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { ParticlesRegistry } from '@molstar/engine/particles-registry';
import { ParticlesRepresentation3D } from '@molstar/engine/state/transforms/particles/representation';
import { Asset } from '@molstar/core/util/assets';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Particle } from '@molstar/model/model/particles/particle-list';
import { RelionStarParticlesProvider } from '@molstar/engine/state/formats/particles/star';
import { ParticleListWithTargets } from '@molstar/engine/state/transforms/particles/ops';
import { getMergedMembers, isMergedRenderObject } from '@molstar/graphics/gl/render-object';
import type { GraphicsRenderObject } from '@molstar/graphics/gl/render-object';
import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';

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
const Particles = 30;

/**
 * 1crn at the particles of a RELION list drawn as `type` on WebGL, seen from `distance` Å of the first particle: the
 * pixels drawn, and the kinds and levels of what draws them
 */
async function render(type: string, structure: object, distance: number) {
  const spec = DefaultPluginSpec();
  const imagePass = defaultImagePassParams();
  const plugin = await HeadlessPluginContext.create(
    { gl: glModule! },
    { ...spec, registry: [...(spec.registry ?? []), ...ParticlesRegistry] },
    { width: Size, height: Size },
    // One sample an image, not the image pass' 16 (the scene drawn once each): the pixels are counted, not compared, and
    // every frame draws the 300 copies, which a software renderer (CI's) does in about a second (at 16 samples the
    // test took minutes there).
    { backend: 'webgl', imagePass: { ...imagePass, multiSample: { ...imagePass.multiSample!, mode: 'off' } } },
  );
  try {
    await plugin.init();
    plugin.canvas3d!.setProps({
      camera: { mode: 'perspective' } as never,
      cameraFog: { name: 'off', params: {} },
      multiSample: { mode: 'off' } as never,
      postprocessing: { occlusion: { name: 'off', params: {} }, outline: { name: 'off', params: {} } },
    });
    // The list's first particles (their rows: the first of nine columns on): every frame draws every copy, and
    // without frag depth (CI's native GL) a spacefill copy is a mesh of its atoms' spheres, seconds a frame of the 300
    const rows = readExample('particles/relion-subtomo.star').toString().split('\n');
    const first = rows.findIndex((row) => row.split('\t').length === 9);
    const star = await plugin.builders.data.rawData({
      data: `${rows.slice(0, first + Particles).join('\n')}\n`,
      label: 'star',
    });
    const { list } = await RelionStarParticlesProvider.parse(plugin, star);
    const particles = list.cell!.obj!.data;
    expect(particles.count).toBe(Particles);
    const targetId = particles.targetInfo.keys().next().value!;
    const file = Asset.File(new File([readExample('1crn.cif')], '1crn.cif'));
    const repr = await plugin
      .build()
      .to(list)
      .apply(ParticleListWithTargets, {
        ...PD.getDefaultValues(ParticleListWithTargets.definition.params!(undefined, plugin)),
        targets: [{ targetId, source: { name: 'file', params: { file, format: 'auto' } } }],
      } as never)
      .apply(ParticlesRepresentation3D, {
        type: { name: 'target', params: { structure: { type, ...structure } } },
        colorTheme: { name: 'uniform', params: { value: 0x00ff00 } },
      } as never)
      .commit();
    const image = () => plugin.getImageRaw({ width: Size, height: Size });
    await image();
    const target = Particle.position(Vec3(), Particle.Location(particles, 0));
    const position = Vec3.add(Vec3(), target, Vec3.create(0, 0, distance));
    plugin.canvas3d!.camera.setState({ target, position, up: Vec3.create(0, 1, 0), fov: Math.PI / 4 }, 0);
    for (let i = 0; i < 3; ++i) await image();
    const pixels = (await image()).data;
    let drawn = 0;
    for (let i = 0; i < pixels.length; i += 4) if (pixels[i + 1] > pixels[i] + 40) drawn += 1;
    const objects = (repr.cell!.obj!.data.repr.renderObjects as GraphicsRenderObject[]).flatMap((o) =>
      isMergedRenderObject(o) ? getMergedMembers(o) : [o],
    );
    const kinds = objects.map((o) => o.type);
    const levels = objects.map(
      (o) => (o.values as { lodLevels?: { ref: { value: LodLevelsValue } } }).lodLevels?.ref.value.length ?? 0,
    );
    expect(plugin.canvas3d!.graphics.takeErrors?.() ?? []).toEqual([]);
    return { drawn, kinds, levels, fragDepth: plugin.canvas3d!.graphics.capabilities.fragDepth };
  } finally {
    plugin.dispose();
  }
}

// a backend that draws no tubes: a cartoon target as the tube's surface in a mesh, not as spacefill
describe('a cartoon target on WebGL', () => {
  (glModule ? it : it.skip)(
    "is drawn as its trace's mesh, with levels by the distance",
    { tags: ['medium'] },
    async () => {
      for (const d of [40, 400]) {
        const spacefill = await render('spacefill', {}, d);
        const plain = await render('cartoon', { lodTolerance: 0 }, d);
        const leveled = await render('cartoon', { lodTolerance: 2 }, d);
        // impostors where the context writes the depth of a fragment, else the spheres' mesh (`checkSphereImpostorSupport`)
        expect(spacefill.kinds).toEqual([spacefill.fragDepth ? 'spheres' : 'mesh']);
        // a mesh, its levels ranges of it; a trace, far thinner than the atoms' spheres
        expect(plain.kinds).toEqual(['mesh']);
        expect(plain.levels).toEqual([0]);
        // its coarsest grid, drawn from afar and standing in till a view near has the finer ones made: all four, an
        // object of their own
        expect(leveled.kinds).toEqual(d === 40 ? ['mesh', 'mesh'] : ['mesh']);
        expect(leveled.levels).toEqual(d === 40 ? [2, 4] : [2]);
        expect(plain.drawn).toBeGreaterThan(spacefill.drawn / 10);
        expect(plain.drawn).toBeLessThan(spacefill.drawn / 2);
        // near: the finest level, as without levels; far: a coarser one, the copies still drawn
        if (d === 40) expect(Math.abs(leveled.drawn - plain.drawn)).toBeLessThan(plain.drawn / 20);
        else expect(leveled.drawn).toBeGreaterThan(plain.drawn / 2);
      }
    },
    120_000,
  );
});
