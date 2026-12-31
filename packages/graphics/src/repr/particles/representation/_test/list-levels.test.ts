/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import type { Color } from '@molstar/core/util/color';
import { CustomProperties } from '@molstar/model/model/custom-property';
import {
  Particle,
  type ParticleList,
  ParticleSites,
  type ParticleTarget,
  ParticleValues,
} from '@molstar/model/model/particles/particle-list';
import { ParticleNesting } from '@molstar/model/model/particles/particle-nesting';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { LocationIterator } from '@molstar/graphics/geo/util/location-iterator';
import { createSiteColorValues, setSiteColorOff } from '@molstar/graphics/gl/renderable/site-color';
import type { ColorTheme } from '@molstar/graphics/theme/color';
import { type ColorLevelsProps, getColorLevelParts, setTargetColorLevels } from '../target/color-levels.js';
import { createListLevel, type ListColoring, setColorThemeList } from '../target/list-levels.js';
import { createParticleTargetPropsProvider, ParticleTargetRepresentationParams } from '../target/params.js';

const Count = 6;
const Targets = Int32Array.of(1, 1, 1, 2, 2, 2);

const target = {
  kind: 'sites',
  sites: ParticleSites.ofQuantized(1, {
    data: Int16Array.of(0, 0, 0, 0),
    origin: Vec3(),
    scale: 0.5,
    typeRadii: Float32Array.of(1.7),
    typeElements: Uint8Array.of(7),
  }),
} as ParticleTarget;

/** two targets of three particles each, each target an entity, of the compartments `compartments` */
function listOf(compartments: ArrayLike<number>): ParticleList {
  const runs = (values: ArrayLike<number>) => {
    const offsets = [0];
    const of: number[] = [];
    for (let i = 0; i < Count; ++i) {
      if (i > 0 && values[i] !== values[i - 1]) offsets.push(i);
      if (i === 0 || values[i] !== values[i - 1]) of.push(values[i]);
    }
    return ParticleValues.ofRuns(Int32Array.of(...offsets, Count), Int32Array.from(of));
  };
  return {
    label: 'test',
    count: Count,
    targets: Targets,
    targetInfo: new Map([1, 2].map((t) => [t, { name: `t${t}`, entity: t }])),
    targetMapping: new Map([
      [1, target],
      [2, target],
    ]),
    entities: runs(Targets),
    entityInfo: new Map([1, 2].map((e) => [e, { name: `e${e}` }])),
    compartments: runs(compartments),
    compartmentInfo: new Map([0, 1].map((c) => [c, { name: `c${c}` }])),
    coordinates: { x: new Float32Array(Count), y: new Float32Array(Count), z: new Float32Array(Count) },
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
  } as unknown as ParticleList;
}

const Alike = [0, 0, 0, 1, 1, 1];
const Mixed = [0, 1, 0, 1, 1, 1];

const props = (...colorings: string[]) =>
  ({
    colorLevels: colorings.map((coloring, i) => ({ coloring, until: i + 1, carbonColor: 'element' })),
    colorLevelOverlap: 0.25,
  }) as ColorLevelsProps;

/** the values of the first target's three particles drawn as spheres with `colorings` */
function valuesOf(list: ParticleList, ...colorings: string[]) {
  const theme = {} as ColorTheme<any>;
  setColorThemeList(theme, list);
  const values = createSiteColorValues();
  const location = Particle.Location(list, 0);
  const it = LocationIterator(1, 3, 1, (_g, i) => {
    location.index = i;
    return location;
  });
  const has = setTargetColorLevels(target, 'spheres', props(...colorings), values, false, 1, theme, it);
  return { values, has };
}
const rgb = (c: Color) => [(c >> 16) & 255, (c >> 8) & 255, c & 255, 255];

describe('levels of color by a particle list', () => {
  it('has a color a target where every particle of each has one, else a color a copy', () => {
    const byTarget = (list: ParticleList, c: ListColoring) => !!createListLevel(list, c)!.targetColor;
    expect(byTarget(listOf(Alike), 'particle-entity')).toBe(true);
    for (const c of ['particle-compartment', 'particle-hierarchy'] as const) {
      expect(byTarget(listOf(Alike), c), c).toBe(true);
      expect(byTarget(listOf(Mixed), c), c).toBe(false);
    }
    expect(byTarget(listOf(Alike), 'particle-index')).toBe(false);
    // what the list tells nothing of
    expect(createListLevel(listOf(Alike), 'particle-attribute')).toBe(undefined);
  });

  it("gives a target's color as its particles' own", () => {
    const list = listOf(Alike);
    for (const c of ['particle-entity', 'particle-compartment', 'particle-hierarchy'] as const) {
      const { theme, targetColor } = createListLevel(list, c)!;
      for (let i = 0; i < Count; ++i) {
        const color = (theme as ColorTheme<any, 'instance'>).color(Particle.Location(list, i), false);
        expect(targetColor!(ParticleValues.get(list.targets, i)), `${c} ${i}`).toBe(color);
      }
      expect(targetColor!(1)).not.toBe(targetColor!(2));
    }
  });

  it("gives the targets of a list's templates their particles' colors, as each is numbered in the whole", () => {
    // the ids of each template and of the list from 0 on
    const info = (name: string) => new Map([0, 1].map((k) => [k, { name: `${name}${k}` }]));
    const template = (name: string) =>
      Particle.create({
        label: name,
        coordinates: new Float32Array(12),
        targets: Int32Array.of(0, 0, 1, 1),
        targetMapping: new Map([0, 1].map((t) => [t, target])),
        targetInfo: new Map([0, 1].map((t) => [t, { name: `${name}${t}`, entity: t, compartment: 1 - t }])),
        entities: Int32Array.of(0, 0, 1, 1),
        entityInfo: info(`${name}-entity`),
        compartments: Int32Array.of(1, 1, 0, 0),
        compartmentInfo: info(`${name}-compartment`),
      } as never);
    const nested = Particle.create({
      label: 'nested',
      coordinates: new Float32Array(9),
      targets: Int32Array.of(0, 1, 2),
      targetMapping: new Map<number, ParticleTarget>([
        [0, { kind: 'particles', particles: template('a') }],
        [1, { kind: 'particles', particles: template('b') }],
        [2, target],
      ]),
      targetInfo: new Map([[2, { name: 'top', entity: 0, compartment: 0 }]]),
      entities: Int32Array.of(-1, -1, 0),
      entityInfo: new Map([[0, { name: 'top' }]]),
      compartments: Int32Array.of(-1, -1, 0),
      compartmentInfo: new Map([[0, { name: 'top' }]]),
    } as never);
    const { targetMapping, pages } = ParticleNesting.getThemeList(nested);
    for (const c of ['particle-entity', 'particle-compartment', 'particle-hierarchy'] as const) {
      const { theme, targetColor } = createListLevel(nested, c)!;
      const seen = new Map<number, Color>();
      for (const { list } of pages!.pages) {
        for (let i = 0; i < list.count; ++i) {
          const t = ParticleValues.get(list.targets, i);
          if (!targetMapping!.has(t)) continue;
          const color = (theme as ColorTheme<any, 'instance'>).color(Particle.Location(list, i), false);
          expect(targetColor!(t), `${c} target ${t}`).toBe(color);
          seen.set(t, color);
        }
      }
      expect(seen.size).toBe(5);
      expect(new Set(seen.values()).size).toBe(5);
    }
  });

  it("gives volumes the list's levels alone, shapes all: a table by a grid's cells never made", () => {
    const { colorLevels, colorLevelOverlap } = props('element', 'particle-entity');
    const p = PD.getDefaultValues(ParticleTargetRepresentationParams);
    const of = createParticleTargetPropsProvider({
      ...p,
      structure: { ...p.structure, colorLevels, colorLevelOverlap },
    });
    const levelsOf = (kind: string) => {
      const t = { kind, volume: {}, shape: { geometry: {} } } as unknown as ParticleTarget;
      const { colorLevels: levels, colorLevelOverlap: overlap } = of(t) as unknown as ColorLevelsProps;
      return [levels.map((l) => l.coloring), overlap];
    };
    expect(levelsOf('volume')).toEqual([['particle-entity'], 0.25]);
    expect(levelsOf('shape')).toEqual([['element', 'particle-entity'], 0.25]);
  });

  it("lets the groups' tables go where only levels by the list are left", () => {
    const theme = {} as ColorTheme<any>;
    setColorThemeList(theme, listOf(Alike));
    const values = createSiteColorValues();
    const set = (...c: string[]) => {
      setTargetColorLevels(target, 'surface', props(...c), values, false, 1, theme);
      return [values.tSiteColor.ref.value.count, values.tSiteType.ref.value.count];
    };
    const none = [1, 2];
    expect(set('element')[0]).toBeGreaterThan(1);
    expect(set('particle-entity')).toEqual(none);
    set('element');
    setSiteColorOff(values);
    expect([values.tSiteColor.ref.value.count, values.tSiteType.ref.value.count]).toEqual(none);
  });

  it('takes a color a copy only for the levels that need it, none left once they are off', () => {
    const list = listOf(Mixed);
    const counts = ({ values: v }: ReturnType<typeof valuesOf>) => [
      v.dSiteColor.ref.value,
      v.dSiteColorList.ref.value,
      v.tSiteColor.ref.value.count > 1,
      v.tTargetColor.ref.value.count,
      v.tCopyColor.ref.value.count,
    ];
    expect(counts(valuesOf(list, 'element'))).toEqual(['groupType', 'off', true, 1, 1]);
    expect(counts(valuesOf(list, 'particle-entity'))).toEqual(['list', 'target', false, 1, 1]);
    expect(counts(valuesOf(list, 'particle-index'))).toEqual(['list', 'copy', false, 1, 3]);
    const both = valuesOf(list, 'element', 'particle-entity', 'particle-index', 'particle-compartment');
    expect(counts(both)).toEqual(['groupType', 'both', true, 1, 6]);
    const { values } = both;
    expect(Array.from(values.uSiteColorSources.ref.value)).toEqual([0, 16, 32, 33]);
    // a copy's levels one after another
    const level = createListLevel(list, 'particle-compartment')!.theme as ColorTheme<any, 'instance'>;
    for (let i = 0; i < 3; ++i) {
      const at = (i * 2 + 1) * 4;
      expect(Array.from(values.tCopyColor.ref.value.array.slice(at, at + 4))).toEqual(
        rgb(level.color(Particle.Location(list, i), false)),
      );
    }
    setSiteColorOff(values);
    expect([values.dSiteColorList.ref.value, values.tCopyColor.ref.value.count]).toEqual(['off', 1]);
  });

  it('leaves out a level the list tells nothing of; colors every part where told', () => {
    expect(valuesOf(listOf(Alike), 'particle-attribute').has).toBe(false);
    const { values } = valuesOf(listOf(Alike), 'particle-attribute', 'particle-entity');
    expect(values.dSiteColorLevels.ref.value).toBe(1);
    expect(values.uSiteColorEnds.ref.value[0]).toBe(2);
    const { colorLevels } = props('secondary-structure', 'particle-entity');
    for (const type of ['spacefill', 'blob-surface', 'cartoon']) {
      expect(getColorLevelParts([target], type, colorLevels), type).toEqual([{ has: [false, true], weight: 1 }]);
    }
  });
});
