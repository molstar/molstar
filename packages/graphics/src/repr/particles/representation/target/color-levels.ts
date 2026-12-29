/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { SortedArray } from '@molstar/core/data/int';
import { ValueCell } from '@molstar/core/util';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { Vec2 } from '@molstar/core/math/linear-algebra/3d/vec2';
import { Vec4 } from '@molstar/core/math/linear-algebra/3d/vec4';
import { Color } from '@molstar/core/util/color';
import { getAdjustedColorMap } from '@molstar/core/util/color/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { RuntimeContext } from '@molstar/core/task';
import type { Geometry } from '@molstar/graphics/geo/geometry/geometry';
import { getLodShare } from '@molstar/graphics/gl/lod-range';
import {
  MaxSiteColorLevels,
  SiteColorSource,
  SiteTypeBytes,
  getSiteColorAlpha,
  OwnSiteColorAlpha,
  setGroupColorsOff,
  type SiteColorValues,
  setListColorsOff,
} from '@molstar/graphics/gl/renderable/site-color';
import { createDataArray, type DataArray } from '@molstar/graphics/gl/renderable/util';
import type { ColorTheme } from '@molstar/graphics/theme/color';
import {
  ElementSymbolColors,
  elementNumberColor,
  elementSymbolColor,
} from '@molstar/graphics/theme/color/element-symbol';
import { getHydrophobicityScale, HydrophobicityColorThemeProvider } from '@molstar/graphics/theme/color/hydrophobicity';
import {
  residueNameColor,
  ResidueNameColors,
  ResidueNameColorThemeProvider,
} from '@molstar/graphics/theme/color/residue-name';
import {
  SecondaryStructureColors,
  SecondaryStructureColorThemeProvider,
} from '@molstar/graphics/theme/color/secondary-structure';
import { SequenceIdColorThemeProvider } from '@molstar/graphics/theme/color/sequence-id';
import { AminoAcidNames, ResidueHydrophobicity } from '@molstar/model/model/structure/model/types';
import { SecondaryStructureProvider } from '@molstar/model/props/computed/secondary-structure';
import { ParticleSites, ParticleSiteTrace, type ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { type Structure, StructureElement, Unit } from '@molstar/model/model/structure';
import type { LocationIterator } from '@molstar/graphics/geo/util/location-iterator';
import {
  createCopyLevelColors,
  createIteratedTargetLevelColors,
  getListLevel,
  isListColoring,
  type ListColoring,
  ListColoringOptions,
  type ListLevel,
  type ListLevels,
} from './list-levels.js';
import { hasTargetTrace } from './target-parts.js';

// Levels of color by group (`SiteColorSchema`): what a target's groups (its atoms, its trace's points) are colored by
// near the camera, a level each, by the same metric its visuals hand over by (`levels-of-detail.md` §10). Asked once a
// target, alike in all its copies; after the last level a particle's color by the representation's theme. A level may
// color the copies whole instead, by the list's themes (`list-levels.ts`)

/** The themes by group a structure's elements are asked, by coloring; an element's own (`elementSymbolColor`) apart */
const GroupThemes = {
  'residue-name': ResidueNameColorThemeProvider,
  'secondary-structure': SecondaryStructureColorThemeProvider,
  'sequence-id': SequenceIdColorThemeProvider,
  hydrophobicity: HydrophobicityColorThemeProvider,
} as const;

/** What a level colors a target's groups by */
export type GroupColoring = 'element' | keyof typeof GroupThemes;

/** What a level colors by: a target's groups, or its copies whole */
export type LevelColoring = GroupColoring | ListColoring;

export const ColorLevelsParams = {
  colorLevels: PD.ObjectList(
    {
      coloring: PD.Select<LevelColoring>('element', [
        ['element', 'Element'],
        ['residue-name', 'Residue Name'],
        ['secondary-structure', 'Secondary Structure'],
        ['sequence-id', 'Sequence Id'],
        ['hydrophobicity', 'Hydrophobicity'],
        ...ListColoringOptions,
      ]),
      until: PD.Numeric(
        0.2,
        { min: 0, max: 100, step: 0.01 },
        { description: 'The Å a pixel covers up to which it colors: its size on screen, as of the distance range.' },
      ),
      carbonColor: PD.Select<'next' | 'particle' | 'element'>(
        'next',
        [
          ['next', 'Next'],
          ['particle', "Particle's Own"],
          ['element', 'Element'],
        ],
        {
          description:
            "A carbon's color: the next level's (no shift of hue across the change), its particle's own (that after all levels) or its element's.",
          hideIf: (p: { coloring: LevelColoring }) => p.coloring !== 'element',
        },
      ),
    },
    (e) => `${e.coloring} until ${e.until}`,
    {
      description:
        "Colors near the camera, by a target's atoms or residues or by what the list tells of each particle, up to 4 levels by size on screen, then the particles' colors. A level a target or its type has no parts for (elements of a cartoon, a sequence id in a particle pack) shows the next one. With any, in place of the element colors by an atom's radius.",
    },
  ),
  colorLevelOverlap: PD.Numeric(
    0.25,
    { min: 0, max: 1, step: 0.05 },
    {
      description: "The share of a color level's end over which it mixes with the next.",
      hideIf: (p: { colorLevels?: readonly unknown[] }) => !p.colorLevels?.length,
    },
  ),
};
export type ColorLevelsProps = PD.Values<typeof ColorLevelsParams>;
export type ColorLevel = ColorLevelsProps['colorLevels'][number];
/** A level by a target's groups */
type GroupLevel = ColorLevel & { readonly coloring: GroupColoring };

const isGroupLevel = (l: ColorLevel): l is GroupLevel => !isListColoring(l.coloring);

/** The levels `props` give, near to far, those over no size left out */
export function getColorLevels(props: Partial<ColorLevelsProps>): readonly ColorLevel[] {
  if (!props.colorLevels?.length) return [];
  return props.colorLevels
    .filter((l) => l.until > 0)
    .sort((a, b) => a.until - b.until)
    .slice(0, MaxSiteColorLevels);
}

export function colorLevelPropsChanged(a: Partial<ColorLevelsProps>, b: Partial<ColorLevelsProps>) {
  return !PD.areEqual(ColorLevelsParams, a as ColorLevelsProps, b as ColorLevelsProps);
}

/** Computes what the levels' themes read of `target`: a target's structure has no custom properties ensured; none: nothing to wait for */
export function attachColorLevels(
  runtime: RuntimeContext,
  target: ParticleTarget,
  props: Partial<ColorLevelsProps>,
): Promise<void> | undefined {
  if (target.kind !== 'structure') return undefined;
  if (!getColorLevels(props).some((l) => l.coloring === 'secondary-structure')) return undefined;
  // computed before: a surface made on demand waits for nothing (its batch open for the turn asked alone)
  if (SecondaryStructureProvider.get(target.structure).value) return undefined;
  return SecondaryStructureProvider.attach({ runtime, assetManager: new DefaultAssetManager() }, target.structure);
}

const CarbonNumber = 6;

/** a level's color of a group, undefined the next level's, `OwnColor` its particle's */
type GroupColor = (group: number) => Color | typeof OwnColor | undefined;
const OwnColor = 'own';

/** what a level of `l` colors a carbon by in place of its element's color */
const CarbonColors = { next: undefined, particle: OwnColor } as const;

/** What the groups of a geometry of a target are: entries of colors, and a group's entry */
interface ColorGroups {
  readonly entries: number;
  readonly count: number;
  /** a group's entry; none: a group an entry */
  readonly entryOf?: (group: number) => number;
  color(level: GroupLevel): GroupColor | undefined;
}

const NoGroups: ColorGroups = { entries: 1, count: 0, color: () => undefined };

/**
 * Whether hydrophobicity tells something of a residue: of a lipid, nucleotide or water nothing, the theme's color of it 0
 * on the scale. A modified amino acid without a value is colored so, as its neighbors are
 */
const hasHydrophobicity = (name: string) => Object.hasOwn(ResidueHydrophobicity, name) || AminoAcidNames.has(name);

/**
 * A level's colors by a residue's name, as the themes color a structure's, undefined for one it tells nothing of (the
 * next level's then); undefined where it colors by another part
 */
function getResidueColor(coloring: GroupColoring): ((name: string) => Color | undefined) | undefined {
  if (coloring === 'hydrophobicity') {
    const { color } = getHydrophobicityScale(HydrophobicityColorThemeProvider.defaultValues);
    return (name) => (hasHydrophobicity(name) ? color(name) : undefined);
  }
  if (coloring === 'residue-name') {
    const { saturation, lightness } = ResidueNameColorThemeProvider.defaultValues;
    const colors = getAdjustedColorMap(ResidueNameColors, saturation, lightness);
    return (name) => residueNameColor(colors, name);
  }
  return undefined;
}

/** `getResidueColor` of each of `names`, undefined for the empty one (not known) */
function getResidueColors(coloring: GroupColoring, names: readonly string[]) {
  const color = getResidueColor(coloring);
  return color && names.map((name) => (name ? color(name) : undefined));
}

/**
 * The color of each `ParticleSiteTrace.Kind`: the secondary structure theme's of a structure; none: a coarse
 * point's
 */
function getKindColors(): Readonly<Record<number, Color | undefined>> {
  const { Kind } = ParticleSiteTrace;
  const { saturation, lightness } = SecondaryStructureColorThemeProvider.defaultValues;
  const colors = getAdjustedColorMap(SecondaryStructureColors, saturation, lightness);
  return {
    [Kind.Coil]: colors.coil,
    [Kind.Helix]: colors.alphaHelix,
    [Kind.Sheet]: colors.betaStrand,
    [Kind.Nucleic]: colors.rna,
    [Kind.Helix3Ten]: colors.threeTenHelix,
    [Kind.HelixPi]: colors.piHelix,
    [Kind.Turn]: colors.turn,
    [Kind.Bend]: colors.bend,
    [Kind.Dna]: colors.dna,
  };
}

function getSitesColorGroups(sites: ParticleSites, kind: ColorLevelsKind): ColorGroups {
  if (kind === 'cartoon') {
    if (!sites.trace) return NoGroups;
    // a point is a residue, of a kind and, where known, a name: an entry each pair of them
    const colors = getKindColors();
    const { kinds, count, residues } = sites.trace;
    const kindCount = Object.keys(ParticleSiteTrace.Kind).length;
    return {
      entries: kindCount * (residues?.names.length ?? 1),
      count,
      entryOf: residues ? (i) => kinds[i] + kindCount * residues.indices[i] : (i) => kinds[i],
      color: (l) => {
        if (l.coloring === 'secondary-structure') return (e) => colors[e % kindCount];
        const byName = residues && getResidueColors(l.coloring, residues.names);
        return byName && ((e) => byName[Math.floor(e / kindCount)]);
      },
    };
  }
  const { quantized } = sites;
  const typeElements = quantized?.typeElements;
  const residues = quantized ? quantized.typeResidues : sites.residues;
  const kinds = quantized ? quantized.typeKinds : sites.kinds;
  return {
    // quantized: a type of theirs
    entries: quantized ? quantized.typeRadii.length : sites.count,
    count: sites.count,
    // the type of a quantized site its fourth value (`ParticleSitesQuantized`)
    entryOf: quantized ? (i) => quantized.data[i * 4 + 3] & 0xffff : undefined,
    color: (l) => {
      if (l.coloring === 'secondary-structure') {
        const colors = kinds && getKindColors();
        // a kind and one more, 0 not known
        return colors && ((e) => colors[kinds[e] - 1]);
      }
      if (l.coloring !== 'element') {
        const byName = residues && getResidueColors(l.coloring, residues.names);
        return byName && ((e) => byName[residues.indices[e]]);
      }
      if (!ParticleSites.hasElements(sites)) return undefined;
      return (e) => {
        const n = typeElements ? typeElements[e] : ParticleSites.getElement(sites, e);
        if (n === 0) return undefined;
        if (n === CarbonNumber && l.carbonColor !== 'element') return CarbonColors[l.carbonColor];
        return elementNumberColor(ElementSymbolColors, n);
      };
    },
  };
}

function getStructureColorGroups(structure: Structure): ColorGroups {
  // in the structure's serial order, unit by unit, as its geometries' groups (`createStructureTargetSizes`)
  const { unitIndices, elementIndices } = structure.serialMapping;
  const location = StructureElement.Location.create(structure);
  return {
    entries: structure.elementCount,
    count: structure.elementCount,
    color: (l) => {
      if (l.coloring === 'element') {
        return (g) => {
          const unit = structure.units[unitIndices[g]];
          // a coarse unit's elements are of no element
          if (!Unit.isAtomic(unit)) return undefined;
          const symbol = unit.model.atomicHierarchy.atoms.type_symbol.value(elementIndices[g]);
          if (symbol === 'C' && l.carbonColor !== 'element') return CarbonColors[l.carbonColor];
          return elementSymbolColor(ElementSymbolColors, symbol);
        };
      }
      const provider = GroupThemes[l.coloring] as ColorTheme.Provider<any>;
      const theme = provider.factory({ structure }, provider.defaultValues) as ColorTheme<any>;
      // a scale's domain in a palette: indices, not colors
      if (theme.palette || theme.granularity === 'uniform' || !('color' in theme)) return undefined;
      return (g) => {
        location.unit = structure.units[unitIndices[g]];
        location.element = elementIndices[g];
        if (l.coloring === 'hydrophobicity' && Unit.isAtomic(location.unit)) {
          const { label_comp_id } = location.unit.model.atomicHierarchy.atoms;
          if (!hasHydrophobicity(label_comp_id.value(location.element))) return undefined;
        }
        return theme.color(location, false) as Color;
      };
    },
  };
}

/** How a target's geometry carries its groups; none: a blob's surface (a blob's group is one atom of many) */
export type ColorLevelsKind = 'spheres' | 'surface' | 'cartoon';

export function getColorLevelsKind(props: { type?: string }, isCartoon: boolean, geometryKind: Geometry['kind']) {
  if (isCartoon) return 'cartoon';
  if (props.type === 'blob-surface') return undefined;
  // a ball & stick's sticks: by the groups of their two balls
  if (geometryKind === 'spheres' || geometryKind === 'cylinders') return 'spheres';
  return geometryKind === 'mesh' || geometryKind === 'texture-mesh' ? 'surface' : undefined;
}

/** The most groups a target is asked for (`getColorLevelParts`), evenly over all of them */
const MaxPartGroups = 1024;

const parts = new WeakMap<ParticleTarget, Map<string, ReadonlyMap<number, number>>>();

/**
 * By which of `levels` (a bit each) have a color for them, and which their particle's own (a bit each past those of the
 * levels): the share of the groups of `target` drawn as `type`
 */
function getTargetColorLevelParts(target: ParticleTarget, type: string, levels: readonly ColorLevel[]) {
  const key = `${type}|${levels.map((l) => `${l.coloring},${l.carbonColor}`).join('|')}`;
  let of = parts.get(target);
  const known = of?.get(key);
  if (known) return known;
  // drawn as spacefill where a cartoon has no trace (`getCartoonTargetChoice`)
  const isCartoon =
    type === 'cartoon' && (target.kind === 'structure' || target.kind === 'sites') && hasTargetTrace(target);
  const isSpheres = type === 'spacefill' || type === 'ball-and-stick' || (type === 'cartoon' && !isCartoon);
  const kind = getColorLevelsKind({ type }, isCartoon, isSpheres ? 'spheres' : 'mesh');
  let groups = NoGroups;
  // the groups drawn; none: all of them
  let drawn: number[] | undefined;
  if (kind && target.kind === 'sites') groups = getSitesColorGroups(target.sites, kind);
  else if (kind && target.kind === 'structure') {
    const { structure } = target;
    groups = getStructureColorGroups(structure);
    if (isCartoon) {
      // a trace is of its polymers' elements alone
      drawn = [];
      let offset = 0;
      for (const unit of structure.units) {
        const { elements, polymerElements } = unit;
        for (let i = 0; i < polymerElements.length; ++i) {
          drawn.push(offset + SortedArray.indexOf(elements, polymerElements[i]));
        }
        offset += elements.length;
      }
    }
  }
  // a level by the list colors every copy whole, whatever it is drawn as
  const all = () => Color(0);
  const colors = levels.map((l) => (isGroupLevel(l) ? groups.color(l) : all));
  const count = drawn ? drawn.length : groups.count;
  const n = Math.min(count, MaxPartGroups);
  const out = new Map<number, number>();
  let listMask = 0;
  levels.forEach((l, k) => (listMask |= isGroupLevel(l) ? 0 : 1 << k));
  const maskOf = (entry: number) => {
    let mask = 0;
    for (let k = 0; k < colors.length; ++k) {
      const color = colors[k]?.(entry);
      if (color !== undefined) mask |= 1 << k;
      if (color === OwnColor) mask |= 1 << (k + levels.length);
    }
    return mask;
  };
  for (let i = 0; i < n; ++i) {
    const at = Math.floor((i * count) / n);
    const group = drawn ? drawn[at] : at;
    const entry = groups.entryOf ? groups.entryOf(group) : group;
    const mask = maskOf(entry);
    out.set(mask, (out.get(mask) ?? 0) + 1 / n);
  }
  if (n === 0) out.set(listMask, 1);
  if (!of || of.size > 7) parts.set(target, (of = new Map()));
  of.set(key, out);
  return out;
}

/** A part of what targets draw, by the levels that have a color for it (else the next one's) */
export interface ColorLevelPart {
  readonly has: readonly boolean[];
  /** the first level whose color for it is its particle's own, that after all levels */
  readonly own?: number;
  /** its share of all groups, each target alike */
  readonly weight: number;
}

/**
 * What `levels` color of `targets` drawn as `type` (their structure's params'), as the values made of them do: the parts
 * of their groups alike by which levels have a color for them, their weights summing to 1; a template's targets its
 * own. Of a large target by a sample of its groups. A level by the list colors all (as if the list tells of it)
 */
export function getColorLevelParts(
  targets: Iterable<ParticleTarget>,
  type: string,
  levels: readonly ColorLevel[],
): ColorLevelPart[] {
  const sum = new Map<number, number>();
  let count = 0;
  const add = (of: Iterable<ParticleTarget>) => {
    for (const target of of) {
      if (target.kind === 'particles') {
        add(target.particles.targetMapping?.values() ?? []);
        continue;
      }
      count += 1;
      for (const [mask, w] of getTargetColorLevelParts(target, type, levels)) sum.set(mask, (sum.get(mask) ?? 0) + w);
    }
  };
  add(targets);
  if (count === 0) return [{ has: levels.map((l) => !isGroupLevel(l)), weight: 1 }];
  return [...sum].map(([mask, w]) => {
    const own = levels.findIndex((_, k) => (mask & (1 << (k + levels.length))) !== 0);
    const part = { has: levels.map((_, k) => (mask & (1 << k)) !== 0), weight: w / count };
    return own < 0 ? part : { ...part, own };
  });
}

/** The most entries a group's type tells (`SiteTypeBytes`), but the one of their mean (`withMeanEntry`) */
const MaxEntries = (1 << 16) - 1;

interface ColorTable {
  /** a texel (rgba) a level of an entry, an entry after another */
  readonly texels: Uint8Array;
  /** a group's entry */
  readonly types: (group: number) => number;
}

/** A texel a level of each entry of `groups`, its alpha whose color it is (`getSiteColorAlpha`) */
function getEntryTexels(groups: ColorGroups, colors: readonly (GroupColor | undefined)[]) {
  const n = colors.length;
  const texels = new Uint8Array(groups.entries * n * 4);
  colors.forEach((getColor, k) => {
    if (!getColor) return;
    for (let i = 0; i < groups.entries; ++i) {
      const color = getColor(i);
      if (color === undefined) continue;
      const o = (i * n + k) * 4;
      if (color !== OwnColor) Color.toArray(color, texels, o);
      texels[o + 3] = color === OwnColor ? OwnSiteColorAlpha : 255;
    }
  });
  return texels;
}

/**
 * The table of `groups`: an entry each of theirs, or, where a group is an entry or they are too many, one a set of
 * colors that occurs (a structure's few elements and residues). Past `MaxEntries` of those (millions of colors) colors
 * a little apart are one
 */
function getColorTable(groups: ColorGroups, colors: readonly (GroupColor | undefined)[]): ColorTable {
  const n = colors.length;
  const texels = getEntryTexels(groups, colors);
  const words = new Uint32Array(texels.buffer);
  if (groups.entryOf && groups.entries <= MaxEntries) return { texels, types: groups.entryOf };

  for (let mask = 0xffffffff; ; mask = ((mask << 1) & 0xfefefefe) >>> 0) {
    const entryOfSet = new Map<string | number, number>();
    const first: number[] = [];
    const setOf = new Uint16Array(groups.entries);
    for (let i = 0; i < groups.entries && first.length <= MaxEntries; ++i) {
      let key: string | number = words[i * n] & mask;
      for (let k = 1; k < n; ++k) key = `${key},${words[i * n + k] & mask}`;
      let entry = entryOfSet.get(key);
      if (entry === undefined) {
        entry = first.length;
        entryOfSet.set(key, entry);
        first.push(i);
      }
      setOf[i] = entry;
    }
    if (first.length > MaxEntries) continue;
    const table = new Uint32Array(first.length * n);
    first.forEach((i, entry) => table.set(words.subarray(i * n, (i + 1) * n), entry * n));
    const { entryOf } = groups;
    return { texels: new Uint8Array(table.buffer), types: entryOf ? (g) => setOf[entryOf(g)] : (g) => setOf[g] };
  }
}

/**
 * `table` by its groups' types with their mean before the others (`MeanSiteColorEntry`), over its `count` groups: a
 * level's colors, its alpha the share of the groups it has one of (the rest the next level's, or, where more are, the
 * particle's own). For what a target is
 * drawn as far away, of no group: colored otherwise (its particle's color) its copies changed color with their shape,
 * scattered over the change of the shape, in place of about a level's end
 */
function withMeanEntry(table: ColorTable, count: number, levels: number): ColorTable {
  const { texels, types } = table;
  const entries = texels.length / (levels * 4);
  const counts = new Uint32Array(entries);
  for (let i = 0; i < count; ++i) counts[types(i)] += 1;
  const out = new Uint8Array(texels.length + levels * 4);
  out.set(texels, levels * 4);
  for (let k = 0; k < levels; ++k) {
    const sum = [0, 0, 0];
    let colored = 0;
    let own = 0;
    for (let e = 0; e < entries; ++e) {
      const o = (e * levels + k) * 4;
      if (texels[o + 3] === OwnSiteColorAlpha) own += counts[e];
      if (counts[e] === 0 || texels[o + 3] !== 255) continue;
      colored += counts[e];
      for (let c = 0; c < 3; ++c) sum[c] += counts[e] * texels[o + c];
    }
    if (colored + own === 0) continue;
    if (colored > 0) for (let c = 0; c < 3; ++c) out[k * 4 + c] = Math.round(sum[c] / colored);
    out[k * 4 + 3] = getSiteColorAlpha(colored, count, own > count - colored - own);
  }
  return { texels: out, types: (g) => types(g) + 1 };
}

const tables = new WeakMap<object, { key: string; table: DataArray<Uint8Array>; types?: DataArray<Uint8Array> }[]>();

/** The arrays of `target`'s groups, one of them for all its surfaces' levels */
function getColorArrays(
  target: ParticleTarget,
  kind: ColorLevelsKind,
  levels: readonly GroupLevel[],
  bySiteType: boolean,
  groupCount: number,
) {
  const types = target.kind === 'sites' && bySiteType ? target.sites.quantized : undefined;
  // spheres drawn from a pack's sites: a table by its types, alike for all its targets, made once
  const byTypes = types && (types.typeResidues ?? types.typeKinds ?? types.typeElements);
  const data =
    byTypes ?? (target.kind === 'sites' ? target.sites : target.kind === 'structure' ? target.structure : undefined);
  // the secondary structure of a structure as computed now
  const version = target.kind === 'structure' ? SecondaryStructureProvider.get(target.structure).version : 0;
  const of = levels.map((l) => `${l.coloring},${l.carbonColor}`).join('|');
  const key = `${kind}|${bySiteType}|${!!types?.typeElements}|${byTypes ? 0 : groupCount}|${version}|${of}`;
  const known = data && tables.get(data)?.find((t) => t.key === key);
  if (known) return known;

  const groups =
    target.kind === 'sites'
      ? getSitesColorGroups(target.sites, kind)
      : target.kind === 'structure'
        ? getStructureColorGroups(target.structure)
        : NoGroups;
  const colors = levels.map((l) => groups.color(l));
  // spheres drawn from sites look an entry up by the site's type itself: each its own, of a color or not. Else, with none
  // of a color, an entry of the next level's alone, its groups' type 0
  let own: ColorTable;
  if (bySiteType) own = { texels: getEntryTexels(groups, colors), types: groups.entryOf ?? ((g) => g) };
  else if (colors.some((c) => c)) own = getColorTable(groups, colors);
  else own = { texels: new Uint8Array(levels.length * 4), types: () => 0 };
  const { texels, types: typeOf } = bySiteType ? own : withMeanEntry(own, groups.count, levels.length);
  const table = createDataArray(texels.length / 4, 4, Uint8Array);
  table.array.set(texels);
  let typeArray: DataArray<Uint8Array> | undefined;
  if (!bySiteType) {
    // of all the target's groups: a surface's own count of them may be none yet (one made on the GPU)
    const il = groups.count;
    typeArray = createDataArray(Math.max(1, il, groupCount) * SiteTypeBytes, 1, Uint8Array);
    for (let i = 0; i < il; ++i) {
      const type = typeOf(i);
      typeArray.array[i * 2] = type & 0xff;
      typeArray.array[i * 2 + 1] = type >> 8;
    }
  }
  const made = { key, table, types: typeArray };
  // the last ones asked: a target drawn as several kinds
  if (data) tables.set(data, [made, ...(tables.get(data) ?? [])].slice(0, 2));
  return made;
}

/** The kind of a list's objects with levels of color: one whatever a target has colors of, so that they merge */
const getLevelsType = (bySiteType: boolean) => (bySiteType ? 'siteType' : 'groupType');

/** The levels a geometry draws of those given, near to far, and where each one's color is (`uSiteColorSources`) */
interface DrawnLevels {
  readonly levels: readonly ColorLevel[];
  readonly sources: readonly number[];
  readonly groups: readonly GroupLevel[];
  readonly list: ListLevels;
}

/**
 * The levels of `props` a geometry of `kind` draws: those by group where it has groups, those by the list where the
 * list tells of them (`listLevel`). Alike for all its list's targets of the kind
 */
function getDrawnLevels(
  kind: ColorLevelsKind | undefined,
  props: Partial<ColorLevelsProps>,
  listLevel: (coloring: ListColoring) => ListLevel | undefined,
): DrawnLevels {
  const levels: ColorLevel[] = [];
  const sources: number[] = [];
  const groups: GroupLevel[] = [];
  const target: ListLevels['target'][number][] = [];
  const copy: ListLevel[] = [];
  for (const l of getColorLevels(props)) {
    if (isListColoring(l.coloring)) {
      const level = listLevel(l.coloring);
      if (!level) continue;
      const { theme, targetColor } = level;
      if (targetColor) {
        sources.push(SiteColorSource.Target + target.length);
        target.push({ theme, targetColor });
      } else {
        sources.push(SiteColorSource.Copy + copy.length);
        copy.push(level);
      }
    } else {
      if (!kind) continue;
      sources.push(SiteColorSource.Group + groups.length);
      groups.push(l as GroupLevel);
    }
    levels.push(l);
  }
  return { levels, sources, groups, list: { target, copy } };
}

/** The levels by the list of `props`, of the list `theme` colors: alike whatever draws them */
export function getListLevels(props: Partial<ColorLevelsProps>, theme: ColorTheme<any, any>): ListLevels {
  return getDrawnLevels(undefined, props, (c) => getListLevel(theme, c)).list;
}

const getListType = ({ target, copy }: ListLevels) =>
  target.length > 0 ? (copy.length > 0 ? 'both' : 'target') : copy.length > 0 ? 'copy' : 'off';

/** The defines of `drawn` levels: one object's */
function getLevelsDefines({ levels, groups, list }: DrawnLevels, bySiteType: boolean) {
  return {
    dSiteColor: groups.length > 0 ? getLevelsType(bySiteType) : 'list',
    dSiteColorLevels: levels.length,
    dSiteColorGroups: groups.length,
    dSiteColorList: getListType(list),
    dTargetColorLevels: list.target.length,
    dCopyColorLevels: list.copy.length,
  };
}

/**
 * The levels of color `props` give into the values of `target`'s geometry of `kind` and `groupCount` groups; whether
 * there are any (off otherwise). A target of no colors by them (beads of no element, a shape) has them too, all the
 * next level's: the defines are the list's, its targets merge into one object, a store draws a type by one. Those by
 * the list (`theme`'s) of the particles `locationIt` iterates; without, their layers left to who holds the instances
 */
export function setTargetColorLevels(
  target: ParticleTarget,
  kind: ColorLevelsKind | undefined,
  props: Partial<ColorLevelsProps>,
  values: SiteColorValues,
  bySiteType: boolean,
  groupCount: number,
  theme: ColorTheme<any, any>,
  locationIt?: LocationIterator,
): boolean {
  const drawn = getDrawnLevels(kind, props, (c) => getListLevel(theme, c));
  const { levels, groups, list } = drawn;
  if (levels.length === 0) return false;
  if (groups.length > 0) {
    const { table, types } = getColorArrays(target, kind!, groups, bySiteType, groupCount);
    ValueCell.updateIfChanged(values.tSiteColor, table);
    if (types) ValueCell.updateIfChanged(values.tSiteType, types);
  } else setGroupColorsOff(values);
  if (list.target.length + list.copy.length === 0) setListColorsOff(values);
  else {
    ValueCell.update(
      values.tTargetColor,
      list.target.length > 0 && locationIt
        ? createIteratedTargetLevelColors(list, locationIt)
        : createDataArray(Math.max(1, list.target.length), 4, Uint8Array),
    );
    ValueCell.update(
      values.tCopyColor,
      list.copy.length > 0 && locationIt
        ? createCopyLevelColors(list, locationIt)
        : createDataArray(Math.max(1, list.copy.length), 4, Uint8Array),
    );
  }
  const defines = getLevelsDefines(drawn, bySiteType);
  for (const [k, v] of Object.entries(defines)) {
    ValueCell.updateIfChanged(values[k as keyof typeof defines] as ValueCell<string | number>, v);
  }
  const share = getLodShare(props.colorLevelOverlap ?? 0);
  const range = values.uSiteColorRange.ref.value;
  if (range[0] !== share || range[1] !== 0) ValueCell.update(values.uSiteColorRange, Vec2.create(share, 0));
  setVec4(
    values.uSiteColorEnds,
    levels.map((l) => l.until),
  );
  setVec4(values.uSiteColorSources, drawn.sources);
  return true;
}

function setVec4(cell: ValueCell<Vec4>, values: readonly number[]) {
  const v = Vec4.create(values[0] ?? 0, values[1] ?? 0, values[2] ?? 0, values[3] ?? 0);
  if (!Vec4.exactEquals(cell.ref.value, v)) ValueCell.update(cell, v);
}

/**
 * The defines `setTargetColorLevels` sets, before there is a geometry (the precompile's signatures), `listLevel` the
 * list's levels; none: off
 */
export function getColorLevelsDefines(
  kind: ColorLevelsKind | undefined,
  props: Partial<ColorLevelsProps>,
  bySiteType: boolean,
  listLevel: (coloring: ListColoring) => ListLevel | undefined,
): { readonly [k: string]: readonly (string | number)[] } | undefined {
  const drawn = getDrawnLevels(kind, props, listLevel);
  if (drawn.levels.length === 0) return undefined;
  return Object.fromEntries(Object.entries(getLevelsDefines(drawn, bySiteType)).map(([k, v]) => [k, [v]]));
}
