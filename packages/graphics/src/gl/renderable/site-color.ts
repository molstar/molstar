/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ValueCell } from '@molstar/core/util';
import { Vec2 } from '@molstar/core/math/linear-algebra/3d/vec2';
import { Vec4 } from '@molstar/core/math/linear-algebra/3d/vec4';
import { DataSpec, DefineSpec, UniformSpec, type Values } from './schema.js';
import { createDataArray } from './util.js';

/** The most levels of color by group an object has (`dSiteColorLevels`): the ends of one vector */
export const MaxSiteColorLevels = 4;

/**
 * An object's colors by group over its primary color near the camera (a particle target's atoms by element, its
 * residues): `dSiteColorLevels` levels of color, near to far, a vertex mixed from one to the next about its end
 * (`uSiteColorEnds`) by the Å a CSS pixel covers at it, as objects' ranges by size on screen (`LodView.layerScale`);
 * or, with 0 levels, one of spheres by their radius on screen (`uSiteColorRange`)
 */
export const SiteColorSchema = {
  /**
   * off; by the site's type (spheres' `dSites`: an entry a type, a merged object's the members' tables packed, a
   * segment's first texel in its data); by group (an entry a group); by the group's type (`tSiteType`, two bytes a
   * group, the low one first: its entry in a table as the site types', the first the groups' mean); `list` levels none
   * of which is by group (`dSiteColorList`)
   */
  dSiteColor: DefineSpec('string', ['off', 'siteType', 'group', 'groupType', 'list']),
  /** the levels; 0: one, by the radius on screen */
  dSiteColorLevels: DefineSpec('number'),
  /** those by group: a texel each of an entry (one after another) */
  dSiteColorGroups: DefineSpec('number'),
  /**
   * the levels by what a particle list tells of a copy, not of its groups: one color a target (`tTargetColor`), a copy
   * (`tCopyColor`), or some of each; their layers a texel while they have none
   */
  dSiteColorList: DefineSpec('string', ['off', 'target', 'copy', 'both']),
  /** the levels of one color a target, a texel each */
  dTargetColorLevels: DefineSpec('number'),
  /** the levels of a color a copy, a texel each of a copy */
  dCopyColorLevels: DefineSpec('number'),
  /** rgb the color, by levels what alpha tells `getSiteColorAlpha`; without, alpha 0 where it is the particle's */
  tSiteColor: DataSpec('rgba8', ['dSiteColor_siteType', 'dSiteColor_group', 'dSiteColor_groupType']),
  tSiteType: DataSpec('r8', ['dSiteColor_groupType']),
  /** the levels' colors of the target (a merged object's by segment) */
  tTargetColor: DataSpec('rgba8', ['dSiteColorList_target', 'dSiteColorList_both']),
  /** the levels' colors of each copy (by instance) */
  tCopyColor: DataSpec('rgba8', ['dSiteColorList_copy', 'dSiteColorList_both']),
  /**
   * without levels the radius on screen in pixels from which the color blends in (x) and from which it is whole (y);
   * with levels the share of an end it mixes over (x)
   */
  uSiteColorRange: UniformSpec('v2', 'material'),
  /** the levels' ends, ascending: the Å a CSS pixel covers */
  uSiteColorEnds: UniformSpec('v4', 'material'),
  /** with levels by the list, where each level's color is: `SiteColorSource` plus its texel of that layer's */
  uSiteColorSources: UniformSpec('v4', 'material'),
};
export type SiteColorValues = Values<typeof SiteColorSchema>;

/** A level's layer (`uSiteColorSources`): the groups' table, the target's texels, the copy's */
export const SiteColorSource = { Group: 0, Target: 16, Copy: 32 } as const;

/** The entry of a table by the groups' types (`groupType`) that is their mean: what is drawn of no group is colored by */
export const MeanSiteColorEntry = 0;

/** The alpha of a level's texel that is the particle's own color; below it the rest is the next level's */
export const OwnSiteColorAlpha = 128;

/**
 * The alpha of a level's texel that colors `colored` of `count` groups (one group: 1 of 1), the others by the next level
 * or, `own`, by the particle's own color: 0 the next level's, `OwnSiteColorAlpha` its own, 255 the level's
 */
export function getSiteColorAlpha(colored: number, count: number, own: boolean) {
  if (colored === count) return 255;
  return Math.round((127 * colored) / count) + (own ? OwnSiteColorAlpha : 0);
}

/** The types `packSiteTypes` holds are below: two in a float, exact */
export const MaxSiteTypes = 4096;

/** The types of a cylinder's start and end in one float (`Cylinders.siteTypes`) */
export const packSiteTypes = (start: number, end: number) => start + end * MaxSiteTypes;

/** The bytes of a group's type (`tSiteType`) */
export const SiteTypeBytes = 2;

/** Values of an object without colors by group: a member's own */
export function createSiteColorMemberValues() {
  return {
    tSiteColor: ValueCell.create(createDataArray(1, 4, Uint8Array)),
    tSiteType: ValueCell.create(createDataArray(SiteTypeBytes, 1, Uint8Array)),
    tTargetColor: ValueCell.create(createDataArray(1, 4, Uint8Array)),
    tCopyColor: ValueCell.create(createDataArray(1, 4, Uint8Array)),
  };
}

/** Values of an object without colors by group: what its merged object's members share */
export function createSiteColorPropValues() {
  return {
    dSiteColor: ValueCell.create('off'),
    dSiteColorLevels: ValueCell.create(0),
    dSiteColorGroups: ValueCell.create(0),
    dSiteColorList: ValueCell.create('off'),
    dTargetColorLevels: ValueCell.create(0),
    dCopyColorLevels: ValueCell.create(0),
    uSiteColorRange: ValueCell.create(Vec2()),
    uSiteColorEnds: ValueCell.create(Vec4()),
    uSiteColorSources: ValueCell.create(Vec4()),
  };
}

/** Values of an object without colors by group */
export function createSiteColorValues(): SiteColorValues {
  return { ...createSiteColorMemberValues(), ...createSiteColorPropValues() };
}

/** No levels by the list: their layers' data let go (a color a copy may be 100 MB) */
export function setListColorsOff(values: SiteColorValues) {
  ValueCell.updateIfChanged(values.dSiteColorList, 'off');
  ValueCell.updateIfChanged(values.dTargetColorLevels, 0);
  ValueCell.updateIfChanged(values.dCopyColorLevels, 0);
  if (values.tTargetColor.ref.value.count > 1) {
    ValueCell.update(values.tTargetColor, createDataArray(1, 4, Uint8Array));
  }
  if (values.tCopyColor.ref.value.count > 1) ValueCell.update(values.tCopyColor, createDataArray(1, 4, Uint8Array));
}

/** No levels by group: their tables let go */
export function setGroupColorsOff(values: SiteColorValues) {
  if (values.tSiteColor.ref.value.count > 1) ValueCell.update(values.tSiteColor, createDataArray(1, 4, Uint8Array));
  if (values.tSiteType.ref.value.count > SiteTypeBytes) {
    ValueCell.update(values.tSiteType, createDataArray(SiteTypeBytes, 1, Uint8Array));
  }
}

/** No colors by group: its counts of levels with it, defines a merge is by */
export function setSiteColorOff(values: SiteColorValues) {
  ValueCell.updateIfChanged(values.dSiteColor, 'off');
  ValueCell.updateIfChanged(values.dSiteColorLevels, 0);
  ValueCell.updateIfChanged(values.dSiteColorGroups, 0);
  setGroupColorsOff(values);
  setListColorsOff(values);
}

/** Whether `type` (`dSiteColor`) reads a table of entries by type, merged by the segments' first texels */
export function isSiteColorTable(type: string | undefined) {
  return type === 'siteType' || type === 'groupType';
}
