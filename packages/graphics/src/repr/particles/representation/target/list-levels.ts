/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { OrderedSet } from '@molstar/core/data/int';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Color } from '@molstar/core/util/color';
import type { LocationIterator } from '@molstar/graphics/geo/util/location-iterator';
import { createDataArray } from '@molstar/graphics/gl/renderable/util';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { ParticleAttributeColorThemeProvider } from '@molstar/graphics/theme/color/particle-attribute';
import { ParticleCompartmentColorThemeProvider } from '@molstar/graphics/theme/color/particle-compartment';
import { ParticleEntityColorThemeProvider } from '@molstar/graphics/theme/color/particle-entity';
import { ParticleHierarchyColorThemeProvider } from '@molstar/graphics/theme/color/particle-hierarchy';
import { ParticleIndexColorThemeProvider } from '@molstar/graphics/theme/color/particle-index';
import { getParticleTargetGroups, Particle, type ParticleList } from '@molstar/model/model/particles/particle-list';
import { isTargetColorConstant } from '@molstar/graphics/theme/color/particle-pages';
import { ParticleNesting } from '@molstar/model/model/particles/particle-nesting';

// Levels of color by what a particle list tells of a copy (`levels-of-detail.md` §10): its list's themes, a color a
// target where every target of the list has one, else a color a copy (4 bytes a copy and level, only while such a
// level is given)

const ListThemes = {
  'particle-entity': ParticleEntityColorThemeProvider,
  'particle-compartment': ParticleCompartmentColorThemeProvider,
  'particle-hierarchy': ParticleHierarchyColorThemeProvider,
  'particle-index': ParticleIndexColorThemeProvider,
  'particle-attribute': ParticleAttributeColorThemeProvider,
} as const;

/** What a level colors a list's copies by, each whole */
export type ListColoring = keyof typeof ListThemes;

export const ListColoringOptions = (Object.keys(ListThemes) as ListColoring[]).map(
  (k) => [k, ListThemes[k].label] as [ListColoring, string],
);

export function isListColoring(coloring: string): coloring is ListColoring {
  return coloring in ListThemes;
}

export interface ListLevel {
  readonly theme: ColorTheme<any>;
  /** a target's color where every target of the list has one; undefined: a color a copy */
  readonly targetColor?: (target: number) => Color;
}

/**
 * `theme`'s color of each target of `particles` where all have one: what it tells of a target (`ColorTheme.targetColor`),
 * else, of a flat list, where each target's particles lie in runs of one color (a pack's by compartment); undefined
 * where a target's particles may differ
 */
function getTargetColors(particles: ParticleList, theme: ColorTheme<any>): ((target: number) => Color) | undefined {
  if (!particles.targetMapping?.size) return undefined;
  const { targetColor } = theme;
  if (targetColor) {
    for (const t of particles.targetMapping.keys()) if (targetColor(t) === undefined) return undefined;
    return (t) => targetColor(t)!;
  }
  if (particles.pages || !theme.particleRuns) return undefined;
  const { targetIds, sets } = getParticleTargetGroups(particles);
  if (!sets.every((set) => isTargetColorConstant(theme, set))) return undefined;
  const colors = new Map<number, Color>();
  const location = Particle.Location(particles, 0);
  sets.forEach((set, g) => {
    location.index = OrderedSet.getAt(set, 0);
    colors.set(targetIds[g], (theme as ColorTheme<any, 'instance'>).color(location, false));
  });
  // a target of no particle: drawn nowhere
  return (t) => colors.get(t) ?? Color(0);
}

/** `coloring` of `list` by its theme's defaults; undefined where the list tells nothing of it (the next level's) */
export function createListLevel(list: ParticleList, coloring: ListColoring): ListLevel | undefined {
  // a list with templates by its leaves, as its own theme is made (no copy expanded)
  const particles = ParticleNesting.hasTemplates(list) ? ParticleNesting.getThemeList(list) : list;
  const provider = ListThemes[coloring] as unknown as ColorTheme.Provider<any>;
  const ctx = { particles };
  if (!provider.isApplicable(ctx)) return undefined;
  const theme = provider.factory(ctx, PD.getDefaultValues(provider.getParams(ctx))) as ColorTheme<any>;
  return { theme, targetColor: getTargetColors(particles, theme) };
}

/** by a representation's color theme the list it is of and the levels asked of it: made again with the theme */
const lists = new WeakMap<object, { list: ParticleList; levels: Map<ListColoring, ListLevel | undefined> }>();

/** Tells the list `theme` colors, whose levels (`getListLevel`) are asked by the theme: before it is drawn by it */
export function setColorThemeList(theme: ColorTheme<any, any>, list: ParticleList) {
  if (lists.get(theme)?.list !== list) lists.set(theme, { list, levels: new Map() });
}

/** The level `coloring` of the list `theme` colors; none of a theme of no list */
export function getListLevel(theme: ColorTheme<any, any>, coloring: ListColoring) {
  const of = lists.get(theme);
  if (!of) return undefined;
  if (!of.levels.has(coloring)) of.levels.set(coloring, createListLevel(of.list, coloring));
  return of.levels.get(coloring);
}

/** The levels of a list drawn: those of a color a target and those of a color a copy, each near to far */
export interface ListLevels {
  readonly target: readonly (ListLevel & { readonly targetColor: (target: number) => Color })[];
  readonly copy: readonly ListLevel[];
}

export const NoListLevels: ListLevels = { target: [], copy: [] };

export function areListLevelsEqual(a: ListLevels, b: ListLevels) {
  const same = (x: readonly ListLevel[], y: readonly ListLevel[]) =>
    x.length === y.length && x.every((l, i) => ColorTheme.areEqual(l.theme, y[i].theme));
  return a === b || (same(a.target, b.target) && same(a.copy, b.copy));
}

/** A texel a level of `count`, each of `n`, from `color`; opaque: every copy has one */
function createLevelTexels(n: number, count: number, color: (i: number, level: number) => Color) {
  const data = createDataArray(Math.max(1, n * count), 4, Uint8Array);
  const { array } = data;
  for (let i = 0, o = 0; i < n; ++i) {
    for (let k = 0; k < count; ++k, o += 4) {
      const c = color(i, k);
      array[o] = (c >> 16) & 255;
      array[o + 1] = (c >> 8) & 255;
      array[o + 2] = c & 255;
      array[o + 3] = 255;
    }
  }
  return data;
}

/** The colors of target `id` by `levels` (`tTargetColor`) */
export function createTargetLevelColors(levels: ListLevels, id: number) {
  return createLevelTexels(1, levels.target.length, (_, k) => levels.target[k].targetColor(id));
}

/** As `createTargetLevelColors` of the target whose particles `locationIt` iterates: by its first one's color */
export function createIteratedTargetLevelColors(levels: ListLevels, locationIt: LocationIterator) {
  locationIt.reset();
  return createLevelTexels(1, levels.target.length, (_, k) =>
    (levels.target[k].theme as ColorTheme<any, 'instance'>).color(locationIt.getInstanceLocation(0), false),
  );
}

/** The colors by `levels` of each particle `locationIt` iterates (`tCopyColor`) */
export function createCopyLevelColors(levels: ListLevels, locationIt: LocationIterator) {
  locationIt.reset();
  return createLevelTexels(locationIt.instanceCount, levels.copy.length, (i, k) =>
    (levels.copy[k].theme as ColorTheme<any, 'instance'>).color(locationIt.getInstanceLocation(i), false),
  );
}
