/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { OrderedSet } from '@molstar/core/data/int';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { Color } from '@molstar/core/util/color';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { ValueCell } from '@molstar/core/util/value-cell';
import { EveryLoci } from '@molstar/model/model/loci';
import { CustomProperties } from '@molstar/model/model/custom-property';
import {
  Particle,
  type ParticleList,
  type ParticleTarget,
  ParticleValues,
} from '@molstar/model/model/particles/particle-list';
import { type ParticlePage, ParticleSlots } from '@molstar/model/model/particles/particle-slots';
import { TextureChanges } from '@molstar/graphics/gl/renderable/texture-changes';
import type { DataArray } from '@molstar/graphics/gl/renderable/util';
import { ParticleIndexColorTheme, ParticleIndexColorThemeParams } from '@molstar/graphics/theme/color/particle-index';
import { Overpaint } from '@molstar/graphics/theme/overpaint';
import { Theme } from '@molstar/graphics/theme/theme';
import { Transparency } from '@molstar/graphics/theme/transparency';
import type { ColorTheme } from '@molstar/graphics/theme/color';
import { ParticleTargetRepresentationParams } from '../target/common.js';
import { createListLevel, setColorThemeList } from '../target/list-levels.js';
import { StorePageSize } from '../target/page-store.js';
import { createTargetPagedObject } from '../target/paged.js';
import type { TargetSlotsObject } from '../target/paged-object.js';
import { createGl } from '../../../../gl/_test/gl.shim.js';
import { createContext } from '../../../../gl/webgl/context.js';

// A page store given more pages than it has room for grows: its pages where they were, so what is marked, layered and
// colored stays, the pages added alone written and uploaded (particle-store.md §1).

/** a page's particles, a store page each */
const PageCount = 16;
/** the pages of a list given whole, a store of no room to spare */
const Pages = 20;

const site = (): ParticleTarget => ({
  kind: 'sites',
  sites: { count: 1, positions: new Float32Array(3), radii: Float32Array.of(1) },
});

function createList(count: number): ParticleList {
  return {
    label: 'list',
    count,
    targets: new Int32Array(count).fill(1),
    targetInfo: new Map([[1, { name: 'one' }]]),
    targetMapping: new Map([[1, site()]]),
    coordinates: Float32Array.from({ length: count * 3 }, (_, k) => k * 4),
    getParticleLabel: (i) => `particle ${i}`,
    sourceData: { kind: 'test', name: 'test', data: {} },
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
  };
}

const ctx = { runtime: SyncRuntimeContext };
const props = PD.getDefaultValues(ParticleTargetRepresentationParams);
const graphics = createContext(createGl(32, 32, {}));

/** a color a particle */
const themeOf = (particles: ParticleList): Theme => ({
  ...Theme.createEmpty(),
  color: ParticleIndexColorTheme({ particles }, PD.getDefaultValues(ParticleIndexColorThemeParams)),
});

const layerOf = (paged: TargetSlotsObject, name: string) =>
  (paged.renderObjects[0]!.values as unknown as Record<string, ValueCell<DataArray<Uint8Array>>>)[name];

/** a store of a list's first pages, the list of a page more (it has no room for), and that of one more than it */
async function createFull() {
  const list = createList((Pages + 2) * PageCount);
  const pages = Array.from({ length: Pages + 2 }, (_, k): ParticlePage => {
    const indices = Int32Array.from({ length: PageCount }, (_, i) => k * PageCount + i);
    return { start: k * PageCount, list: Particle.subset(list, indices) };
  });
  const first = ParticleSlots.create(list, list.count, pages.slice(0, Pages));
  const next = ParticleSlots.create(list, list.count, pages.slice(0, Pages + 1), first);
  const last = ParticleSlots.create(list, list.count, pages, next);
  expect(ParticleSlots.getChanges(first, next)!.added.length).toBe(1);
  const theme = themeOf(first);
  const paged = createTargetPagedObject(0, graphics);
  await paged.update(ctx, first, theme, props);
  expect(paged.store.pageCapacity).toBe(Pages);
  return { first, next, last, theme, paged };
}

/** some of `slots`' particles painted */
function paint(of: TargetSlotsObject, slots: ParticleList) {
  const loci = Particle.Loci(slots, OrderedSet.ofSortedArray(Int32Array.of(3, 40, 41, 300)));
  of.setLayers({ overpaint: Overpaint(loci.kind, [{ loci, color: Color(0x00ff00), clear: false }]) } as never);
  return loci;
}

describe('a page store past its room', () => {
  it('keeps its marks, its layers and its colors, the page added alone written and uploaded', async () => {
    const { first, next, theme, paged } = await createFull();
    paged.mark(paint(paged, first), MarkerAction.Select);

    const names = ['tColor', 'tMarker', 'tOverpaint'] as const;
    const held = names.map((n) => {
      const { version, value } = layerOf(paged, n).ref;
      return { version, count: value.count, array: value.array.slice() };
    });
    expect(held.map((h) => h.array.some((v) => v !== 0))).toEqual([true, true, true]);
    const average = paged.renderObjects[0]!.values.markerAverage.ref.value;

    await paged.update(ctx, next, theme, props);
    const { pageCapacity } = paged.store;
    expect(pageCapacity).toBe(2 * Pages);
    // what is marked of twice the entries
    expect(paged.renderObjects[0]!.values.markerAverage.ref.value).toBeCloseTo(average / 2, 12);

    // as a store made of the longer list, marked and layered so
    const fresh = createTargetPagedObject(0, graphics);
    await fresh.update(ctx, next, theme, props);
    fresh.mark(paint(fresh, next), MarkerAction.Select);

    const added = Pages * StorePageSize;
    names.forEach((name, i) => {
      const { value, version } = layerOf(paged, name).ref;
      const itemSize = held[i].array.length / held[i].count;
      expect(value.count, name).toBe(pageCapacity * StorePageSize);
      expect(value.hasRoom, name).toBe(true);
      const last = held[i].array;
      expect(Buffer.compare(value.array.subarray(0, last.length), last), name).toBe(0);
      const whole = layerOf(fresh, name).ref.value.array;
      const drawn = (added + PageCount) * itemSize;
      expect(Buffer.compare(value.array.subarray(0, drawn), whole.subarray(0, drawn)), name).toBe(0);
      const uploaded = TextureChanges.get(value, held[i].version, version);
      // a color of the page added alone; the others' new room too (a marker there is read before it is written)
      const end = name === 'tColor' ? added + PageCount : value.count;
      expect(uploaded, name).toEqual([added, end]);
    });
  });

  it('makes its markers as something is marked, a texel until then and once made again', async () => {
    const { first, next, theme, paged } = await createFull();
    const count = () => layerOf(paged, 'tMarker').ref.value.count;
    const { markerStatus, uMarker } = paged.renderObjects[0]!.values;
    expect([count(), markerStatus.ref.value, uMarker.ref.value]).toEqual([1, 0, 0]);
    const loci = Particle.Loci(first, OrderedSet.ofBounds(3, 40));
    // nothing to take away, nothing it holds
    for (const l of [loci, EveryLoci]) expect(paged.mark(l, MarkerAction.RemoveHighlight)).toBe(false);
    expect(paged.mark(Particle.Loci(first, OrderedSet.Empty), MarkerAction.Highlight)).toBe(false);
    expect(count()).toBe(1);

    // a page more: none made for it
    await paged.update(ctx, next, theme, props);
    expect(paged.store.pageCapacity).toBe(2 * Pages);
    expect(count()).toBe(1);
    expect(paged.mark(loci, MarkerAction.Highlight)).toBe(true);
    expect([count(), markerStatus.ref.value]).toEqual([2 * Pages * StorePageSize, -1]);
    // kept once made: a highlight comes and goes
    expect(paged.mark(loci, MarkerAction.RemoveHighlight)).toBe(true);
    expect([count(), markerStatus.ref.value]).toEqual([2 * Pages * StorePageSize, 0]);

    await paged.update(ctx, next, theme, { ...props, alpha: 0.5 });
    expect(layerOf(paged, 'tMarker').ref.value.count).toBe(1);
  });

  it('counts the markers there are where one is changed while the page is added', async () => {
    const { first, next, theme, paged } = await createFull();
    const { markerAverage, markerStatus } = paged.renderObjects[0]!.values;
    paged.mark(Particle.Loci(first, OrderedSet.ofBounds(3, 40)), MarkerAction.Highlight);
    expect([markerAverage.ref.value > 0, markerStatus.ref.value]).toEqual([true, -1]);
    const adding = paged.update(ctx, next, theme, props);
    // the page is the store's, its markers not made yet
    expect(paged.store.pageCapacity).toBe(2 * Pages);
    expect(layerOf(paged, 'tMarker').ref.value.count).toBe(Pages * StorePageSize);
    expect(paged.mark(EveryLoci, MarkerAction.RemoveHighlight)).toBe(true);
    await adding;
    expect([markerAverage.ref.value, markerStatus.ref.value]).toEqual([0, 0]);

    const other = await createFull();
    const values = other.paged.renderObjects[0]!.values;
    const update = other.paged.update(ctx, other.next, other.theme, props);
    other.paged.mark(EveryLoci, MarkerAction.Highlight);
    await update;
    // all there were, none of the page added
    expect([values.markerAverage.ref.value, values.markerStatus.ref.value]).toEqual([0.5, -1]);
  });

  it('gives a layer on every loci to the pages added, those of a store made smaller too', async () => {
    const { next, last, theme, paged } = await createFull();
    paged.setLayers({ transparency: Transparency('every-loci', [{ loci: EveryLoci, value: 1 }]) } as never);
    const other = { ...props, alpha: 0.5 };
    for (const [list, by, pages] of [
      [next, props, 2 * Pages],
      // made again for its list alone, then a page more
      [next, other, Pages + 1],
      [last, other, 2 * (Pages + 1)],
    ] as const) {
      await paged.update(ctx, list, theme, by);
      expect(paged.store.pageCapacity).toBe(pages);
      const { array, count } = layerOf(paged, 'tTransparency').ref.value;
      expect(count).toBe(pages * StorePageSize);
      expect(array.findIndex((v) => v !== 255)).toBe(-1);
    }
  });

  it('gives all its pages the layers set while a page was added, of the list being drawn', async () => {
    const { next, theme, paged } = await createFull();
    const adding = paged.update(ctx, next, theme, props);
    paint(paged, next);
    await adding;
    const fresh = createTargetPagedObject(0, graphics);
    await fresh.update(ctx, next, theme, props);
    paint(fresh, next);
    const [painted, whole] = [paged, fresh].map((o) => layerOf(o, 'tOverpaint').ref.value.array);
    expect(whole.some((v) => v !== 0)).toBe(true);
    expect(Buffer.compare(painted.subarray(0, whole.length), whole)).toBe(0);
  });
});

describe('a page store of several levels of a color a particle', () => {
  it('has the colors of each, the first and those after it', async () => {
    const count = 3 * PageCount;
    const list: ParticleList = {
      ...createList(count),
      compartments: ParticleValues.ofRuns(Int32Array.of(0, 7, count), Int32Array.of(0, 1)),
      compartmentInfo: new Map([0, 1].map((c) => [c, { name: `c${c}` }])),
    };
    const theme = themeOf(list);
    setColorThemeList(theme.color, list);
    const colorings = ['particle-index', 'particle-compartment'] as const;
    const colorLevels = colorings.map((coloring, i) => ({ coloring, until: i + 1, carbonColor: 'element' }));
    const paged = createTargetPagedObject(0, graphics);
    const slots = ParticleSlots.create(list, count, [{ start: 0, list }]);
    await paged.update(ctx, slots, theme, { ...props, structure: { ...props.structure, colorLevels } } as typeof props);
    const { array } = layerOf(paged, 'tCopyColor').ref.value;
    colorings.forEach((coloring, k) => {
      const level = createListLevel(list, coloring)!;
      expect(level.targetColor, coloring).toBe(undefined);
      const { color } = level.theme as ColorTheme<any, 'instance'>;
      for (let i = 0; i < count; ++i) {
        const at = (i * colorings.length + k) * 4;
        const expected = Color.toRgb(color(Particle.Location(list, i), false));
        expect(Array.from(array.subarray(at, at + 3)), `${coloring} ${i}`).toEqual(expected);
      }
    });
  });
});
