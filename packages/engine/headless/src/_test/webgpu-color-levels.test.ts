/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { readFileSync } from 'node:fs';
import { createRequire } from 'node:module';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { Interval, type OrderedSet } from '@molstar/core/data/int';
import { Color } from '@molstar/core/util/color';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { Asset } from '@molstar/core/util/assets';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PluginContext } from '@molstar/engine/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { ParticlesRegistry } from '@molstar/engine/particles-registry';
import { ParticlePackProvider } from '@molstar/engine/state/formats/particles/pack';
import { RelionStarParticlesProvider } from '@molstar/engine/state/formats/particles/star';
import { ParticleListWithTargets } from '@molstar/engine/state/transforms/particles/ops';
import { ParticlesRepresentation3D } from '@molstar/engine/state/transforms/particles/representation';
import { RuntimeContext } from '@molstar/core/task';
import { CIF, type CifFile } from '@molstar/io/reader/cif';
import { createParticleListFromMmcifAssembly } from '@molstar/model/formats/particles/mmcif';
import {
  Particle,
  type ParticleList,
  ParticleSites,
  type ParticleTarget,
} from '@molstar/model/model/particles/particle-list';
import { writeParticlePack } from '@molstar/model/formats/particles/pack';
import { getInteriorParam } from '@molstar/graphics/geo/geometry/interior';
import { ParticleEntityColorThemeProvider } from '@molstar/graphics/theme/color/particle-entity';
import { ParticleIndexColorThemeProvider } from '@molstar/graphics/theme/color/particle-index';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const readExample = (name: string) => readFileSync(new URL(`../../../../../data/examples/${name}`, import.meta.url));

const require = createRequire(import.meta.url);
let glModule: typeof import('gl') | undefined;
try {
  glModule = require('gl') as typeof import('gl');
  glModule(1, 1)?.getExtension('STACKGL_destroy_context')?.destroy();
} catch {
  glModule = undefined;
}

const Size = 128;
/** crambin's copy fills the view */
const Distance = 45;
const Fov = Math.PI / 4;

type Kind = 'spacefill' | 'cartoon' | 'gaussian-surface' | 'molecular-surface' | 'blob-surface';
type Source = 'structure' | 'pack' | 'chains' | 'chainA' | 'chainB' | 'chainC' | 'chainD';
interface Level {
  coloring: string;
  until: number;
  carbonColor?: string;
}

let plugin: PluginContext;
const lists: Record<Source, { ref: string; center?: Vec3 }> = {} as never;
let time = now();

async function settle() {
  const canvas = plugin.canvas3d!;
  for (let k = 0; k < 8; ++k) {
    canvas.commit(true);
    canvas.requestDraw();
    canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
    await canvas.graphics.resources.pending.whenReady();
    await new Promise((resolve) => setTimeout(resolve, 2));
  }
}

/** the image of the list drawn green with `levels`, from `distance`; its pixels drawn and those not green */
async function render(
  source: Source,
  kind: Kind,
  pageStore: 'auto' | 'on',
  levels: Level[],
  {
    distance = Distance,
    fov = Fov,
    params = {} as object,
    overlap = 0,
    from = undefined as Level[] | undefined,
    painted = 0,
    theme = { name: 'uniform', params: { value: 0x00ff00 } } as { name: string; params?: object },
  } = {},
) {
  const { ref } = lists[source];
  const getParams = (of: Level[]) =>
    ({
      type: {
        name: 'target',
        params: {
          pageStore,
          ignoreLight: true,
          structure: {
            type: kind,
            quality: 'medium',
            siteColor: { name: 'off', params: {} },
            colorLevels: of.map((l) => ({ carbonColor: 'next', ...l })),
            colorLevelOverlap: overlap,
            // the inside in the color of the outside: a pixel of it may show at an edge, by the renderer's rounding
            interior: { ...PD.getDefaultValues(getInteriorParam().params), colorStrength: 0 },
            ...params,
          },
        },
      },
      colorTheme: theme,
      sizeTheme: { name: 'uniform', params: { value: 1 } },
    }) as never;
  const repr = await plugin
    .build()
    .to(ref)
    .apply(ParticlesRepresentation3D, getParams(from ?? levels))
    .commit();
  const canvas = plugin.canvas3d!;
  canvas.commit(true);
  // one center of a list whatever it is drawn as, its first scene's
  const center = (lists[source].center ??=
    source.startsWith('chain') && source !== 'chains'
      ? lists.chains.center!
      : Vec3.clone(canvas.boundingSphere.center));
  const position = Vec3.add(Vec3(), center, Vec3.create(0, 0, distance));
  canvas.camera.setState(
    { target: center, position, up: Vec3.unitY, fov, radius: distance * 0.7, radiusMax: distance * 0.7 },
    0,
  );
  await settle();
  if (from) {
    // drawn by others first, its surfaces made: changed in place
    await plugin.build().to(repr.ref).update(getParams(levels)).commit();
    await settle();
  }
  if (painted) {
    // its first particles red
    const list = plugin.state.data.cells.get(ref)!.obj!.data as ParticleList;
    const loci = Particle.Loci(list, Interval.ofLength(painted as OrderedSet.Index));
    const { repr: r } = repr.cell!.obj!.data;
    r.setState({ overpaint: { kind: 'particle-loci', layers: [{ loci, color: Color(0xff0000), clear: false }] } });
    canvas.update(r);
    await settle();
  }
  const { passes } = plugin.canvas3dContext!;
  const pixels = await canvas.graphics.readRenderTarget(passes.draw.drawTarget, 0, 0, Size, Size);
  const errors = canvas.graphics.takeErrors?.() ?? [];
  const made = repr.cell!.obj!.data.repr.renderObjects as { type: string; values: any }[];
  const objects = made.map((o) => o.type).sort();
  const types = made.reduce((n, o) => n + (o.values.tSiteType?.ref.value.count ?? 0), 0);
  const copies = Math.max(...made.map((o) => o.values.tCopyColor?.ref.value.count ?? 0));
  await plugin.build().delete(repr.ref).commit();
  expect(errors).toEqual([]);
  let drawn = 0;
  let other = 0;
  for (let i = 0; i < pixels.length; i += 4) {
    if (pixels[i] + pixels[i + 1] + pixels[i + 2] < 30) continue;
    drawn += 1;
    if (Math.max(pixels[i], pixels[i + 2]) > pixels[i + 1] * 0.4) other += 1;
  }
  return { drawn, other, pixels, objects, types, copies };
}

/** the pixels off by more than a rounding */
function differ(a: ArrayLike<number>, b: ArrayLike<number>) {
  let n = 0;
  for (let i = 0; i < a.length; i += 4) {
    if (Math.abs(a[i] - b[i]) > 8 || Math.abs(a[i + 1] - b[i + 1]) > 8 || Math.abs(a[i + 2] - b[i + 2]) > 8) n += 1;
  }
  return n;
}

/** which of red, green and blue a shaded color has: over half its largest */
const hue = (c: ArrayLike<number>) => {
  const m = Math.max(c[0], c[1], c[2]) / 2;
  return (c[0] > m ? 1 : 0) + (c[1] > m ? 2 : 0) + (c[2] > m ? 4 : 0);
};

/** the Å a pixel covers at `distance` */
const at = (distance: number, fov = Fov) => (distance * 2 * Math.tan(fov / 2)) / Size;

const Near: Level[] = [{ coloring: 'element', until: 10 }];

/** a pack of the chains `asymIds` (none: all) of a file, a target each, with their traces; its list's ref */
async function addPack(cif: { isError: boolean; result?: unknown }, asymIds: string[]) {
  if (cif.isError) throw new Error('not read');
  const list = await createParticleListFromMmcifAssembly(RuntimeContext.Synchronous, cif.result as CifFile, {
    assemblyId: '1',
    variant: 'standard',
    asymIds,
    traces: true,
  });
  const pack = await plugin.builders.data.rawData({ data: await writeParticlePack(list), label: 'pack' });
  return (await ParticlePackProvider.parse(plugin, pack)).list.ref;
}

async function setup(create: (spec: ReturnType<typeof DefaultPluginSpec>) => PluginContext | Promise<PluginContext>) {
  const spec = DefaultPluginSpec();
  plugin = await create({ ...spec, registry: [...(spec.registry ?? []), ...ParticlesRegistry] });
  await plugin.init();
  const canvas = plugin.canvas3d!;
  canvas.setProps((p) => ({
    camera: { ...p.camera, mode: 'perspective', manualReset: true },
    cameraFog: { name: 'off', params: {} },
    multiSample: { ...p.multiSample, mode: 'off' },
    postprocessing: {
      ...p.postprocessing,
      antialiasing: { name: 'off', params: {} },
      occlusion: { name: 'off', params: {} },
      outline: { name: 'off', params: {} },
    },
    renderer: { ...p.renderer, backgroundColor: 0x000000 as never },
  }));

  const rows = readExample('particles/relion-subtomo.star').toString().split('\n');
  const first = rows.findIndex((row) => row.split('\t').length === 9);
  const star = await plugin.builders.data.rawData({ data: `${rows.slice(0, first + 1).join('\n')}\n`, label: 's' });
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
  lists.structure = { ref: list.ref };

  // a pack of the same molecule, with its trace
  const text = await CIF.parseText(readExample('1crn.cif').toString()).run();
  lists.pack = { ref: await addPack(text, []) };
}

/** four chains of a complex, a target each */
async function addChains() {
  const cif = await CIF.parse(new Uint8Array(readExample('1tup.bcif'))).run();
  lists.chains = { ref: await addPack(cif, ['A', 'B', 'C', 'D']) };
}

/** a level by the list drawn as the list's theme of it: by copy, by target, and with a level by group before it */
async function expectListLevels(kind: Kind, store: 'auto' | 'on') {
  const from = { distance: 200 };
  const green = await render('chains', kind, store, [], from);
  expect(green.drawn, kind).toBeGreaterThan(200);
  const particles = plugin.state.data.cells.get(lists.chains.ref)!.obj!.data as ParticleList;
  for (const [name, provider] of [
    ['particle-index', ParticleIndexColorThemeProvider],
    ['particle-entity', ParticleEntityColorThemeProvider],
  ] as const) {
    const params = PD.getDefaultValues(provider.getParams({ particles }));
    const theme = await render('chains', kind, store, [], { ...from, theme: { name, params } });
    const level = await render('chains', kind, store, [{ coloring: name, until: 10 }], from);
    expect(level.drawn, name).toBe(green.drawn);
    expect(differ(level.pixels, theme.pixels), `${kind} ${store} ${name}`).toBe(0);
    if (name === 'particle-index') {
      expect(differ(level.pixels, green.pixels)).toBeGreaterThan(green.drawn / 2);
      expect(level.copies).toBeGreaterThan(1);
    } else if (name === 'particle-entity') expect(level.copies).toBe(1);
    // past its end the representation's
    const past = await render('chains', kind, store, [{ coloring: name, until: at(200) / 4 }], from);
    expect(differ(past.pixels, green.pixels), name).toBe(0);
  }
  // a list of no compartments: nothing to color by, the next color
  const none = await render('chains', kind, store, [{ coloring: 'particle-hierarchy', until: 10 }], from);
  expect(differ(none.pixels, green.pixels), kind).toBe(0);
  // all kinds of level together, changed in place: the nearest that has a color; let go again
  const group = { coloring: 'element', until: 5, carbonColor: 'element' };
  const both = [
    { coloring: 'particle-entity', until: at(200) / 4 },
    group,
    { coloring: 'particle-index', until: 10 },
    { coloring: 'particle-entity', until: 20 },
  ];
  const near = await render('chains', kind, store, both, { ...from, from: [] });
  const own = await render('chains', kind, store, [group, { coloring: 'particle-index', until: 10 }], from);
  expect(differ(near.pixels, own.pixels), kind).toBe(0);
  // a carbon its particle's own color, whatever level is next (a cartoon and a blob surface have no atoms)
  if (kind === 'spacefill' || kind === 'gaussian-surface') {
    const index = { coloring: 'particle-index', until: 20 };
    const element = { coloring: 'element', until: 10 };
    const alone = await render('chains', kind, store, [element], from);
    const kept = await render('chains', kind, store, [{ ...element, carbonColor: 'particle' }, index], from);
    const next = await render('chains', kind, store, [element, index], from);
    expect(differ(kept.pixels, alone.pixels), kind).toBe(0);
    expect(differ(kept.pixels, next.pixels), kind).toBeGreaterThan(100);
  }
  const off = await render('chains', kind, store, [], { ...from, from: both });
  expect(differ(off.pixels, green.pixels), kind).toBe(0);
  expect(off.copies).toBe(1);
}

describe.skipIf(!WebGPU.module)('levels of color on WebGPU', () => {
  beforeAll(async () => {
    await setup((spec) => createWebGPUPlugin(spec, { width: Size, height: Size }));
  }, 120_000);
  afterAll(() => plugin?.dispose());

  const cases: [Source, Kind, 'auto' | 'on'][] = [];
  for (const source of ['structure', 'pack'] as const) {
    for (const store of ['auto', 'on'] as const) {
      for (const kind of ['spacefill', 'gaussian-surface', 'molecular-surface'] as const) {
        cases.push([source, kind, store]);
      }
    }
  }

  it.each(cases)(
    '%s, %s by element near, not far (page store %s)',
    { tags: ['medium'] },
    async (source, kind, store) => {
      const none = await render(source, kind, store, []);
      expect(none.drawn).toBeGreaterThan(1000);
      expect(none.other).toBe(0);
      const near = await render(source, kind, store, Near);
      expect(near.drawn).toBe(none.drawn);
      // nitrogens, oxygens and sulfurs
      expect(near.other).toBeGreaterThan(100);
      expect(near.other).toBeLessThan(near.drawn);
      const far = await render(source, kind, store, [{ coloring: 'element', until: at(Distance) / 4 }]);
      expect(differ(far.pixels, none.pixels)).toBe(0);
    },
  );

  it('colors a surface by the atoms its spheres show', { tags: ['medium'] }, async () => {
    // both by element, carbons too: mostly the same hue at a pixel (shaded each by its own normals)
    const levels = [{ coloring: 'element', until: 10, carbonColor: 'element' }];
    const spheres = await render('structure', 'spacefill', 'auto', levels);
    for (const source of ['structure', 'pack'] as const) {
      const own = source === 'structure' ? spheres : await render(source, 'spacefill', 'auto', levels);
      const surface = await render(source, 'molecular-surface', 'auto', levels);
      let same = 0;
      let both = 0;
      for (let i = 0; i < own.pixels.length; i += 4) {
        const a = own.pixels.subarray(i, i + 3);
        const b = surface.pixels.subarray(i, i + 3);
        if (a[0] + a[1] + a[2] < 30 || b[0] + b[1] + b[2] < 30) continue;
        both += 1;
        if (hue(a) === hue(b)) same += 1;
      }
      expect(same / both, source).toBeGreaterThan(0.6);
    }
  });

  it.each([
    ['structure', 'auto'],
    ['structure', 'on'],
    ['pack', 'auto'],
    ['pack', 'on'],
  ] as const)(
    'a cartoon of a %s by secondary structure, elements left out (page store %s)',
    { tags: ['medium'] },
    async (source, store) => {
      const none = await render(source, 'cartoon', store, []);
      expect(none.drawn).toBeGreaterThan(200);
      const levels = [{ coloring: 'secondary-structure', until: 10 }];
      const colored = await render(source, 'cartoon', store, levels);
      expect(colored.drawn).toBe(none.drawn);
      expect(colored.other).toBeGreaterThan(colored.drawn / 2);
      if (source === 'structure') return;
      // an element level before it has nothing of a trace: the next level's color
      const both = await render(source, 'cartoon', store, [{ coloring: 'element', until: 5 }, ...levels]);
      expect(differ(both.pixels, colored.pixels)).toBe(0);
      const element = await render(source, 'cartoon', store, Near);
      expect(differ(element.pixels, none.pixels)).toBe(0);
    },
  );

  it.each(['spacefill', 'gaussian-surface', 'cartoon'] as const)(
    '%s of a structure by residue, then by the next',
    { tags: ['medium'] },
    async (kind) => {
      const residue = await render('structure', kind, 'auto', [{ coloring: 'residue-name', until: 10 }]);
      expect(residue.other).toBeGreaterThan(residue.drawn / 4);
      // a level before it that ends nearer changes nothing here; one that ends farther is under it
      const levels = [
        { coloring: 'element', until: at(Distance) / 4, carbonColor: 'element' },
        { coloring: 'residue-name', until: 10 },
        { coloring: 'hydrophobicity', until: 20 },
      ];
      expect(
        differ(
          (await render('structure', kind, 'on', levels)).pixels,
          (await render('structure', kind, 'on', levels.slice(1, 2))).pixels,
        ),
      ).toBe(0);
      expect(differ((await render('structure', kind, 'auto', levels)).pixels, residue.pixels)).toBe(0);
    },
  );

  it('of several targets in one object: each colored as alone', { tags: ['medium'], timeout: 60_000 }, async () => {
    const cif = await CIF.parse(new Uint8Array(readExample('1tup.bcif'))).run();
    const chains = { chainA: 'A', chainB: 'B', chainC: 'C', chainD: 'D' } as const;
    lists.chains = { ref: await addPack(cif, Object.values(chains)) };
    for (const [name, id] of Object.entries(chains))
      lists[name as keyof typeof chains] = { ref: await addPack(cif, [id]) };
    const levels = [
      { coloring: 'element', until: 5, carbonColor: 'next' },
      { coloring: 'secondary-structure', until: 10 },
    ];
    for (const kind of ['spacefill', 'gaussian-surface', 'cartoon'] as const) {
      for (const store of ['auto', 'on'] as const) {
        // the share of the pixels that are none of the chains' drawn alone (at other levels of detail a few, off the store)
        const getOff = async (by: Level[]) => {
          const whole = await render('chains', kind, store, by, { distance: 200 });
          expect(whole.other > 200, kind).toBe(by.length > 0);
          const alone: Uint8Array[] = [];
          for (const name of Object.keys(chains)) {
            alone.push((await render(name as Source, kind, store, by, { distance: 200 })).pixels as Uint8Array);
          }
          let off = 0;
          for (let i = 0; i < whole.pixels.length; i += 4) {
            const c = whole.pixels.subarray(i, i + 4);
            if (c[0] + c[1] + c[2] >= 30 && alone.every((a) => differ(c, a.subarray(i, i + 4)) > 0)) off += 1;
          }
          return off / whole.drawn;
        };
        expect((await getOff(levels)) - (await getOff([])), `${kind} ${store}`).toBeLessThan(0.02);
      }
    }
  });

  it('stay on the copies not overpainted, the paint over the others', async () => {
    for (const store of ['auto', 'on'] as const) {
      const plain = await render('chains', 'gaussian-surface', store, Near, { distance: 200 });
      const one = await render('chains', 'gaussian-surface', store, Near, { distance: 200, painted: 1 });
      let changed = 0;
      let off = 0;
      for (let i = 0; i < one.pixels.length; i += 4) {
        const c = one.pixels.subarray(i, i + 4);
        if (differ(c, plain.pixels.subarray(i, i + 4)) === 0) continue;
        changed += 1;
        // the paint's red as shaded (oxygen's has a twentieth of green and blue)
        if (Math.max(c[1], c[2]) > 2 + c[0] * 0.03) off += 1;
      }
      expect(changed, store).toBeGreaterThan(plain.drawn * 0.05);
      expect(changed, store).toBeLessThan(plain.drawn * 0.7);
      expect(off, store).toBeLessThan(plain.drawn * 0.005);
    }
  });

  it('of targets of several kinds, atoms and beads: one object, its surfaces made', { tags: ['medium'] }, async () => {
    const cif = await CIF.parse(new Uint8Array(readExample('1tup.bcif'))).run();
    const ref = await addPack(cif, ['A', 'B', 'C']);
    const pack = plugin.state.data.cells.get(ref)!.obj!.data as ParticleList;
    const targetId = [...pack.targetInfo.keys()][1];
    const file = Asset.File(new File([readExample('1crn.cif')], '1crn.cif'));
    const mixed = await plugin
      .build()
      .to(ref)
      .apply(ParticleListWithTargets, {
        ...PD.getDefaultValues(ParticleListWithTargets.definition.params!(undefined, plugin)),
        targets: [{ targetId, source: { name: 'file', params: { file, format: 'auto' } } }],
      } as never)
      .commit();
    const list = mixed.cell!.obj!.data as ParticleList;
    expect(new Set([...list.targetMapping!.values()].map((t) => t.kind))).toEqual(new Set(['sites', 'structure']));
    // the atoms of one of them of no known element
    const mapping = list.targetMapping as Map<number, ParticleTarget>;
    const [bead] = [...mapping].find(([, t]) => t.kind === 'sites')!;
    const { sites } = mapping.get(bead) as Extract<ParticleTarget, { kind: 'sites' }>;
    const { typeElements: _, ...quantized } = sites.quantized!;
    mapping.set(bead, { kind: 'sites', sites: ParticleSites.ofQuantized(sites.count, quantized) } as ParticleTarget);
    lists.chains = { ref: mixed.ref };
    for (const store of ['auto', 'on'] as const) {
      const none = await render('chains', 'gaussian-surface', store, [], { distance: 200 });
      expect(none.other).toBe(0);
      const near = await render('chains', 'gaussian-surface', store, Near, { distance: 200 });
      // as fine as without, not their octahedra
      expect(Math.abs(near.drawn - none.drawn), store).toBeLessThan(none.drawn * 0.01);
      expect(near.other, store).toBeGreaterThan(200);
      expect(near.other, store).toBeLessThan(near.drawn);
      expect(near.objects, store).toEqual(none.objects);
      // the types of the groups there are, not a pool's records each a target's
      const groups = [...mapping.values()].reduce(
        (n, t) => n + (t.kind === 'sites' ? t.sites.count : t.kind === 'structure' ? t.structure.elementCount : 0),
        0,
      );
      // (and the room a store's layers are laid out with, `SourceMinRoom`)
      expect(near.types, store).toBeLessThan(groups * 2 * 1.1 + (store === 'on' ? 1 << 14 : 0));
    }
  });

  it.each(cases)(
    '%s, %s: changed in place as made with (page store %s)',
    { tags: ['medium'] },
    async (source, kind, store) => {
      const near = await render(source, kind, store, Near);
      const none = await render(source, kind, store, []);
      const by = [...Near, { coloring: 'hydrophobicity', until: 20 }];
      expect(differ((await render(source, kind, store, Near, { from: [] })).pixels, near.pixels)).toBe(0);
      expect(differ((await render(source, kind, store, [], { from: Near })).pixels, none.pixels)).toBe(0);
      expect(differ((await render(source, kind, store, Near, { from: by })).pixels, near.pixels)).toBe(0);
    },
  );

  it.each([
    ['gaussian-surface', 'auto', 'hydrophobicity'],
    ['gaussian-surface', 'on', 'hydrophobicity'],
    ['cartoon', 'auto', 'secondary-structure'],
    ['cartoon', 'on', 'secondary-structure'],
  ] as const)(
    "%s far away (page store %s): its octahedron by its groups' mean",
    { tags: ['medium'] },
    async (kind, store, coloring) => {
      // its octahedron from near on
      const params = { lodFarPixels: 1e4 };
      const none = await render('pack', kind, store, [], { params });
      const shape = await render('pack', kind, store, []);
      expect(none.drawn).toBeGreaterThan(200);
      expect(differ(none.pixels, shape.pixels)).toBeGreaterThan(100);
      expect(none.other).toBe(0);
      const whole = await render('pack', kind, store, [{ coloring, until: 10 }], { params });
      expect(whole.drawn).toBe(none.drawn);
      expect(whole.other).toBeGreaterThan(whole.drawn * 0.95);
      // past the level's end the particle's
      const past = await render('pack', kind, store, [{ coloring, until: at(Distance) / 4 }], { params });
      expect(differ(past.pixels, none.pixels)).toBe(0);
    },
  );

  it('a blob surface has no atoms', async () => {
    const none = await render('pack', 'blob-surface', 'auto', []);
    const near = await render('pack', 'blob-surface', 'auto', Near);
    expect(differ(near.pixels, none.pixels)).toBe(0);
  });

  it.each(
    (['auto', 'on'] as const).flatMap((store) =>
      (['spacefill', 'cartoon', 'gaussian-surface', 'blob-surface'] as const).map((kind) => [kind, store] as const),
    ),
  )(
    "%s by the list's own colorings as by its themes (page store %s)",
    {
      tags: ['medium'],
      timeout: 120_000,
    },
    async (kind, store) => {
      await addChains();
      await expectListLevels(kind, store);
    },
  );

  it('changes where a layer handing over at its end does, whatever the field of view', async () => {
    // at the copy's center half through; the share of green the same by another field of view and distance alike
    for (const kind of ['spacefill', 'molecular-surface'] as const) {
      const until = at(Distance);
      const wide = Fov * 1.5;
      const same = (Distance * Math.tan(Fov / 2)) / Math.tan(wide / 2);
      for (const [distance, fov] of [
        [Distance, Fov],
        [same, wide],
      ]) {
        const level = (end: number) =>
          render('structure', kind, 'auto', [{ coloring: 'element', until: end, carbonColor: 'element' }], {
            distance,
            fov,
            overlap: 0,
          });
        const across = (await level(until)).other;
        const all = (await level(until * 3)).other;
        expect((await level(until / 3)).other, `${kind} ${fov}`).toBe(0);
        // the half of the molecule toward the camera is what is seen, all but its rim nearer than its center
        expect(across, `${kind} ${fov}`).toBeGreaterThan(all / 2);
        expect(across, `${kind} ${fov}`).toBeLessThan(all);
      }
    }
  });
});

describe.skipIf(!glModule)('levels of color on WebGL', () => {
  beforeAll(async () => {
    await setup((spec) => new HeadlessPluginContext({ gl: glModule! }, spec, { width: Size, height: Size }));
  }, 120_000);
  afterAll(() => plugin?.dispose());

  it.each(['structure', 'pack'] as const)(
    '%s: spheres, surfaces and cartoons',
    { tags: ['medium'], timeout: 120_000 },
    async (source) => {
      for (const [kind, coloring] of [
        ['spacefill', 'element'],
        ['gaussian-surface', 'element'],
        ['cartoon', 'secondary-structure'],
      ] as const) {
        const none = await render(source, kind, 'auto', []);
        expect(none.other, kind).toBe(0);
        const near = await render(source, kind, 'auto', [{ coloring, until: 10 }]);
        expect(near.drawn, kind).toBe(none.drawn);
        expect(near.other, kind).toBeGreaterThan(100);
        const far = await render(source, kind, 'auto', [{ coloring, until: at(Distance) / 4 }]);
        expect(differ(far.pixels, none.pixels), kind).toBe(0);
      }
    },
  );

  it("spheres and surfaces by the list's own colorings as by its themes", {
    tags: ['medium'],
    timeout: 120_000,
  }, async () => {
    await addChains();
    for (const kind of ['spacefill', 'gaussian-surface', 'cartoon'] as const) await expectListLevels(kind, 'auto');
  });
});
