/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { vi } from 'vitest';
import { OrderedSet } from '@molstar/core/data/int';
import { PCG } from '@molstar/core/data/util/hash-functions';
import { type Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { Color } from '@molstar/core/util/color';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Canvas3D } from '@molstar/graphics/canvas3d/canvas3d';
import { isMergedRenderObject } from '@molstar/graphics/gl/render-object';
import type { WebGPUContext } from '@molstar/graphics/gl/webgpu/context';
import { ParticleTargetRepresentationProvider } from '@molstar/graphics/repr/particles/representation/target/representation';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { BuiltInColorThemes } from '@molstar/graphics/theme/color/catalog';
import { SizeTheme } from '@molstar/graphics/theme/size';
import { CustomProperties } from '@molstar/model/model/custom-property';
import { Particle, type ParticleList, type ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { ParticleNesting } from '@molstar/model/model/particles/particle-nesting';
import type { StepClock } from './step-clock.js';

// A sheet of copies of two targets, and a representation of a list's targets on a WebGPU canvas, on a page store or off.

export const SheetStep = 45;
/** the middle of a sheet of `side` copies a row */
export const getSheetCenter = (side: number) =>
  Vec3.create(((side - 1) / 2) * SheetStep, ((side - 1) / 2) * SheetStep, 0);

/** a wound chain with a trace: spheres, a ribbon, a closed surface */
export function createMolecule(k: number, count = 80): ParticleTarget {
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

/** a sheet of turned copies of two targets, `side` a row, in no order of their place */
export function createSheet(spheres?: number, side = 4): ParticleList {
  const count = side * side;
  const coordinates = new Float32Array(count * 3);
  const rotations = new Float32Array(count * 4);
  const targets = new Int32Array(count);
  for (let i = 0; i < count; ++i) {
    const c = (i * 7) % count;
    coordinates.set([(c % side) * SheetStep, Math.floor(c / side) * SheetStep, 0], i * 3);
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

/** two copies of the sheet, the second turned, and a molecule by itself */
export function createNested(sheet: ParticleList, center = getSheetCenter(4)) {
  return Particle.create({
    label: 'nested',
    coordinates: Float32Array.of(0, 0, 0, 260, 0, 0, 130, 130, 0),
    rotations: Float32Array.of(0, 0, 0, 1, 0, 0, Math.SQRT1_2, Math.SQRT1_2, 0, 0, 0, 1) as never,
    targets: Int32Array.of(0, 0, 1),
    targetMapping: new Map<number, ParticleTarget>([
      [0, { kind: 'particles', particles: sheet, center: center }],
      [1, createMolecule(0, 6)],
    ]),
  } as never);
}

/** one site, overlapping its neighbors (a dense packing: a cover, not a lattice of dots) */
export const GridSite: ParticleTarget = {
  kind: 'sites',
  sites: { count: 1, positions: Float32Array.of(0, 0, 0), radii: Float32Array.of(3) },
};

export function createList(fields: Partial<ParticleList> & Pick<ParticleList, 'count' | 'coordinates' | 'targets'>) {
  return {
    targetInfo: new Map(),
    getParticleLabel: (i: number) => `particle ${i}`,
    sourceData: { kind: 'test', name: 'test', data: {} },
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
    ...fields,
  } as ParticleList;
}

/** an 8³ grid of 4 Å, two targets (alternating slabs along z), an entity a target: coarse levels of its own */
function createTemplate(of = GridSite) {
  const n = 512;
  const coordinates = new Float32Array(n * 3);
  for (let i = 0; i < n; ++i)
    coordinates.set([(i % 8) * 4, (Math.floor(i / 8) % 8) * 4, Math.floor(i / 64) * 4], i * 3);
  const targets = Int32Array.from({ length: n }, (_, i) => Math.floor(i / 64) % 2);
  return createList({
    label: 'template',
    count: n,
    coordinates,
    targets,
    targetInfo: new Map([
      [0, { name: 'a' }],
      [1, { name: 'b' }],
    ]),
    targetMapping: new Map([
      [0, of],
      [1, of],
    ]),
    entities: Int32Array.from(targets),
    entityInfo: new Map([
      [0, { name: 'A' }],
      [1, { name: 'B' }],
    ]),
  });
}

/** four copies of the template on a line 100 Å apart */
export function createNestedGrid(of = GridSite) {
  return createList({
    label: 'nested',
    count: 4,
    coordinates: Float32Array.of(0, 0, 0, 100, 0, 0, 200, 0, 0, 300, 0, 0),
    targets: new Int32Array(4),
    targetInfo: new Map([[0, { name: 'copy' }]]),
    targetMapping: new Map<number, ParticleTarget>([
      [0, { kind: 'particles', particles: createTemplate(of), center: Vec3.create(14, 14, 14) }],
    ]),
  });
}

export interface TargetReprOptions {
  list: ParticleList;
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
  target: Vec3;
  radius?: number;
}
export type TargetRepr = ReturnType<typeof ParticleTargetRepresentationProvider.factory>;

/** `f` with a representation of the targets of `o.list` on `canvas`, its camera on them */
export async function withTargetRepr<T>(
  canvas: Canvas3D,
  o: TargetReprOptions,
  f: (repr: TargetRepr) => Promise<T>,
): Promise<T> {
  const { graphics } = canvas;
  const { list } = o;
  const themes = {
    colorThemeRegistry: ColorTheme.createRegistry(),
    sizeThemeRegistry: SizeTheme.createRegistry(),
  };
  const provider = ParticleTargetRepresentationProvider;
  const repr = provider.factory({ graphics, ...themes } as never, provider.getParams);
  try {
    const name = o.color ?? 'particle-index';
    themes.colorThemeRegistry.add(BuiltInColorThemes[name] as never);
    // as the state's transform makes it: a list with templates themed by its leaves
    const ctx = {
      particles: ParticleNesting.hasTemplates(list) ? ParticleNesting.getThemeList(list) : list,
    } as never;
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
    canvas.camera.setState(canvas.camera.getFocus(o.target, o.radius ?? 90), 0);
    return await f(repr);
  } finally {
    canvas.remove(repr);
    canvas.commit(true);
    repr.destroy();
  }
}

/** whether all of `repr` is drawn of a page store */
export const isOnStore = (repr: TargetRepr) =>
  repr.renderObjects.every((r) => isMergedRenderObject(r) && !!r.merged.source?.paged);

/** the pixels that differ between two images by more than antialiasing's rounding */
export function countDiffering(a: Uint8Array, b: Uint8Array) {
  let n = 0;
  for (let i = 0; i < a.length; i += 4) {
    if (Math.max(...[0, 1, 2].map((c) => Math.abs(a[i + c] - b[i + c]))) > 16) n += 1;
  }
  return n;
}

/** what `readImage` gives the pixels in, which Node has none of */
export function stubImageData() {
  if (typeof ImageData !== 'undefined') return;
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

export const readImage = async (canvas: Canvas3D) =>
  new Uint8Array((await (canvas.graphics as WebGPUContext).readDrawingBuffer()).data);

/**
 * Ticks `canvas`, which draws the frames it asks for, until it draws none, nor once `idleMs` passed (what it asks for by
 * a timer comes within the default; 0: not waited for); the frames drawn, undefined where it never rests
 */
export async function drawToRest(canvas: Canvas3D, clock: StepClock, idleMs = 300): Promise<number | undefined> {
  const graphics = canvas.graphics as WebGPUContext;
  const { pending } = graphics.resources;
  let frames = 0;
  const sub = canvas.frameDrawn.subscribe(() => void ++frames);
  try {
    let time: number = now();
    // the frames drawn as time last passed
    let passedAt = -1;
    for (let ticks = 0, idle = 0; ticks < 400; ++ticks) {
      const before = frames;
      canvas.tick((time += 100) as now.Timestamp, { isSynchronous: true });
      await graphics.waitForGpuCommandsComplete();
      await new Promise((resolve) => setImmediate(resolve));
      await pending.whenQuietSettled();
      await pending.whenReady();
      idle = frames === before ? idle + 1 : 0;
      if (idle < 3) continue;
      if (idleMs === 0 || passedAt === frames) return frames;
      await clock.pass(idleMs);
      passedAt = frames;
      idle = 0;
    }
    return undefined;
  } finally {
    sub.unsubscribe();
  }
}
