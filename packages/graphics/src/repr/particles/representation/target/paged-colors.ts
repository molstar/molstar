/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The colors of a page store's blocks (`paged.ts`) by a list's themes, written at their store pages, and those of its
// members (a color a target)

import type { Color } from '@molstar/core/util/color';
import { ValueCell } from '@molstar/core/util/value-cell';
import { createObjectColor } from '@molstar/graphics/geo/geometry/color-data';
import type { MergeableValues, MergeRecord } from '@molstar/graphics/gl/renderable/merged';
import type { Theme } from '@molstar/graphics/theme/theme';
import type { ParticleList, ParticleTarget } from '@molstar/model/model/particles/particle-list';
import type { ParticlePage } from '@molstar/model/model/particles/particle-slots';
import { TextureChanges } from '@molstar/graphics/gl/renderable/texture-changes';
import { createDataArray, type DataArray } from '@molstar/graphics/gl/renderable/util';
import type { ColorTheme } from '@molstar/graphics/theme/color';
import { fillParticleColors } from '@molstar/graphics/theme/color/particle-pages';
import { createTargetLevelColors, type ListLevels } from './list-levels.js';
import { StorePageBits, StorePageSize, type StoreBlock } from './page-store.js';
import type { StoreCoarseLevels } from './paged-object.js';

/** Writes the colors of the blocks of `pages` (by key), `coarse` the blocks of templates' coarse levels */
export function createPagedColors(pages: ReadonlyMap<number, ParticlePage>, coarse: StoreCoarseLevels) {
  let colorScratch = new Uint8Array(0);
  let templateScratch = new Uint8Array(0);
  /**
   * the template whose colors `templateScratch` holds in this pass of `fillColors` (cleared before each: a theme's
   * colors another's), filled once for its block and its coarse levels'. Why: filled a block each, the yeast cell's
   * 31.5 M particles four times (itself and its three levels: 0.9 s of its 6 s load)
   */
  let templateFilled: ParticleList | undefined;
  function getTemplateColors(template: ParticleList, theme: ColorTheme<any>) {
    if (templateFilled !== template) {
      if (templateScratch.length < template.count * 4) templateScratch = new Uint8Array(template.count * 4);
      fillParticleColors(theme, template, templateScratch, 0);
      templateFilled = template;
    }
    return templateScratch;
  }
  /**
   * `block`'s colors by `theme` into its store pages' texels of `array`, the one `slot` of `stride` of each particle: the
   * ranges written. A template's coarse level's its template's
   * particles' (`coarse`: the theme's of the template, not of a sample). `templateFilled` cleared before a pass
   */
  function fillColors(
    block: StoreBlock,
    theme: ColorTheme<any>,
    array: Uint8Array,
    stride: number,
    slot: number,
    ranges: number[],
  ) {
    const page = pages.get(block.key)!;
    const n = block.count;
    const level = coarse.get(block.key);
    let source: Uint8Array;
    if (level) {
      const from = new Uint32Array(getTemplateColors(pages.get(level.of)!.list, theme).buffer);
      if (colorScratch.length < n * 4) colorScratch = new Uint8Array(n * 4);
      // a color a word
      const to = new Uint32Array(colorScratch.buffer);
      const { indices } = level;
      for (let i = 0; i < n; ++i) to[i] = from[indices[i]];
      source = colorScratch;
    } else if (block.template) {
      source = getTemplateColors(page.list, theme);
    } else {
      if (colorScratch.length < n * 4) colorScratch = new Uint8Array(n * 4);
      fillParticleColors(theme, page.list, colorScratch, 0);
      source = colorScratch;
    }
    for (let k = 0; k < block.pages.length; ++k) {
      const lo = k << StorePageBits;
      const hi = Math.min(n, lo + StorePageSize);
      const at = block.pages[k] << StorePageBits;
      if (stride === 1) array.set(source.subarray(lo * 4, hi * 4), at * 4);
      else {
        for (let i = lo, o = (at * stride + slot) * 4; i < hi; ++i, o += stride * 4) {
          array[o] = source[i * 4];
          array[o + 1] = source[i * 4 + 1];
          array[o + 2] = source[i * 4 + 2];
          array[o + 3] = source[i * 4 + 3];
        }
      }
      if (slot === 0) ranges.push(at * stride, (at + hi - lo) * stride);
    }
  }
  /** the colors of `blocks` by each of `themes` into `cell` (a texel a theme of a particle); `all`: the whole of it */
  function writeColors(
    cell: ValueCell<DataArray<Uint8Array>>,
    themes: readonly ColorTheme<any>[],
    blocks: Iterable<StoreBlock>,
    all: boolean,
  ) {
    const ranges: number[] = [];
    themes.forEach((theme, slot) => {
      templateFilled = undefined;
      for (const block of blocks) fillColors(block, theme, cell.ref.value.array, themes.length, slot, ranges);
    });
    TextureChanges.update(cell, all ? undefined : ranges);
  }

  return {
    writeColors,
    /** lets go of the template whose colors the last pass filled */
    releaseColors() {
      templateFilled = undefined;
    },
  };
}

/**
 * `values`' colors one `color` (`createObjectColor`'s cells' values: the shared values' their color type, a record's
 * its texel alone)
 */
export function setMemberColor(values: MergeableValues | MergeRecord, color: Color) {
  const object = createObjectColor(color) as unknown as { [k: string]: ValueCell<any> };
  const cells = values as unknown as { [k: string]: ValueCell<any> | undefined };
  for (const k in object) {
    const cell = cells[k];
    if (cell) ValueCell.update(cell, object[k].ref.value);
  }
}
/** a record's colors by the levels of a color a target: `target`'s, none of an empty one's */
export function setMemberLevelColors(listLevels: ListLevels, values: MergeableValues | MergeRecord, target?: number) {
  const cell = (values as { tTargetColor?: ValueCell<DataArray<Uint8Array>> }).tTargetColor;
  const count = listLevels.target.length;
  if (!cell || count === 0) return;
  ValueCell.update(
    cell,
    target === undefined ? createDataArray(count, 4, Uint8Array) : createTargetLevelColors(listLevels, target),
  );
}
/**
 * whether `theme` gives each of `targets` its color (`known`: those of them it gave one already, not asked again,
 * but those `replaced`)
 */
export function isByMember(
  theme: Theme,
  targets: ReadonlyMap<number, ParticleTarget>,
  known?: ReadonlyMap<number, ParticleTarget>,
  replaced?: ReadonlySet<number>,
) {
  const targetColor = (theme.color as ColorTheme<any>).targetColor;
  if (!targetColor) return false;
  for (const t of targets.keys()) {
    if ((!known?.has(t) || replaced?.has(t)) && targetColor(t) === undefined) return false;
  }
  return true;
}
