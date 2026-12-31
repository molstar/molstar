/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { ValueCell } from '@molstar/core/util';
import { ColorNames } from '@molstar/core/util/color/names';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Vec4 } from '@molstar/core/math/linear-algebra';
import { Spheres } from '@molstar/graphics/geo/geometry/spheres/spheres';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { BaseGeometry } from '@molstar/graphics/geo/geometry/base';
import { ownLayerCells } from '@molstar/graphics/geo/geometry/empty-layers';
import { getMergeKey, type MergeableValues, sharesMergeKey } from '../renderable/merged.js';
import { conformLodLevels, getLayoutMergeKey } from '../renderable/merge-key.js';
import { getMergeLodKey } from '../renderable/merge-lod-key.js';
import type { LodLevelsValue } from '../renderable.js';

type Cells = { [k: string]: ValueCell<unknown> | undefined };

function values(change?: (v: Cells) => void) {
  const centers = new Float32Array([0, 0, 0, 1, 0, 0]);
  const s = Spheres.create(centers, new Float32Array(2), 2);
  const props = PD.getDefaultValues(Spheres.Params);
  const v = Spheres.Utils.createValuesSimple(s, props, ColorNames.orange, 1) as unknown as Cells;
  change?.(v);
  return v as unknown as MergeableValues;
}

const arenaA = { vertexArena: {} };
const arenaB = { vertexArena: {} };
const inArena = (arena: object) => (v: Cells) => {
  v.dIsoArena = ValueCell.create(true);
  v.meta = ValueCell.create({ arena });
};

const Changes: [string, ((v: Cells) => void) | undefined][] = [
  ['none', undefined],
  ['a define', (v) => ValueCell.update(v.dColorType!, 'instance')],
  ['a boolean define', (v) => ValueCell.update(v.dUsePalette!, !v.dUsePalette!.ref.value)],
  ['an extra define', (v) => (v.dExtraForTest = ValueCell.create(1))],
  ['a define gone', (v) => delete v.dUsePalette],
  ['the instance granularity', (v) => ValueCell.update(v.uInstanceGranularity!, !v.uInstanceGranularity!.ref.value)],
  ['the color type', (v) => ValueCell.update(v.colorType!, 'instance')],
  ['uLod', (v) => ValueCell.update(v.uLod!, Vec4.create(1, 2, 3, 4))],
  ['uLod, equal components', (v) => ValueCell.update(v.uLod!, Vec4.clone(v.uLod!.ref.value as Vec4))],
  ['the sides drawn', (v) => ValueCell.update(v.uDoubleSided!, !v.uDoubleSided!.ref.value)],
  ['the level ranges', (v) => ValueCell.update(v.lodLevels!, [[0, 10, 1, 1]])],
  ['in an arena', inArena(arenaA)],
];

describe('sharesMergeKey', () => {
  it('compares as the keys do: values against shared values of any change', () => {
    for (const [what, change] of Changes) {
      for (const [sharedWhat, sharedChange] of [...Changes, ['another arena', inArena(arenaB)] as const]) {
        const expected = getMergeKey(values(change)) === getMergeKey(values(sharedChange));
        expect(sharesMergeKey(values(change), values(sharedChange)), `${what} against ${sharedWhat}`).toBe(expected);
      }
    }
    // the same arena merges, another does not
    expect(sharesMergeKey(values(inArena(arenaA)), values(inArena(arenaA)))).toBe(true);
    expect(sharesMergeKey(values(inArena(arenaA)), values(inArena(arenaB)))).toBe(false);
  });

  it('follows the shared values changed after their key was read', () => {
    const shared = values();
    expect(sharesMergeKey(values(), shared)).toBe(true);
    ValueCell.update((shared as unknown as Cells).dColorType!, 'instance');
    expect(sharesMergeKey(values(), shared)).toBe(false);
    expect(
      sharesMergeKey(
        values((v) => ValueCell.update(v.dColorType!, 'instance')),
        shared,
      ),
    ).toBe(true);
  });

  it('follows the finest grid of items with levels by patterns, set again after their key was read', () => {
    const withLevel = (level: number) => (v: Cells) => (v.itemLevel = ValueCell.create(level));
    const shared = values(withLevel(0));
    const key = getMergeKey(shared);
    expect(sharesMergeKey(values(withLevel(0)), shared)).toBe(true);
    expect(sharesMergeKey(values(withLevel(1)), shared)).toBe(false);
    ValueCell.update((shared as unknown as Cells).itemLevel as ValueCell<number>, 1);
    expect(getMergeKey(shared)).not.toBe(key);
    expect(getMergeKey(shared)).toBe(getMergeKey(values(withLevel(1))));
    expect(sharesMergeKey(values(withLevel(1)), shared)).toBe(true);
    // a merged object's layout is not of the grid (its members keep their data), but of what else the key holds
    expect(getLayoutMergeKey(shared)).toBe(getLayoutMergeKey(values(withLevel(0))));
    expect(getLayoutMergeKey(shared)).not.toBe(
      getLayoutMergeKey(values((v) => (withLevel(1)(v), ValueCell.update(v.dColorType!, 'instance')))),
    );
  });

  it('follows the sides drawn, no part of the layout', () => {
    const shared = values();
    const key = getMergeKey(shared);
    const layout = getLayoutMergeKey(shared);
    const cell = (shared as unknown as Cells).uDoubleSided as ValueCell<boolean>;
    ValueCell.update(cell, !cell.ref.value);
    expect(getMergeKey(shared)).not.toBe(key);
    expect(getLayoutMergeKey(shared)).toBe(layout);
    expect(sharesMergeKey(values(), shared)).toBe(false);
  });

  it('compares a record (its shared values its prototype) by the keys', () => {
    const shared = values();
    const record = Object.create(shared) as { [k: string]: unknown };
    record.dExtraForTest = ValueCell.create(1);
    const expected = getMergeKey(record as unknown as MergeableValues) === getMergeKey(shared);
    expect(sharesMergeKey(record as unknown as MergeableValues, shared)).toBe(expected);
  });

  it("compares a merged member's values over its visual's template (inherited) as the plain values' keys", () => {
    const props = PD.getDefaultValues(Mesh.Params);
    const template = Mesh.Utils.createTemplateValues!(props);
    const member = (change?: (v: Cells) => void) => {
      const s = BaseGeometry.createSimple(ColorNames.orange, 1);
      const m = Mesh.Utils.createMemberValues!(Mesh.createEmpty(), s.transform, s.locationIterator, s.theme, props);
      const v = Object.setPrototypeOf(m, template) as Cells;
      change?.(v);
      return v as unknown as MergeableValues;
    };
    // a part's shared values: a member's over fresh template values
    const shared = (change?: (v: Cells) => void) =>
      Object.assign(Mesh.Utils.createTemplateValues!(props), member(change)) as unknown as MergeableValues;
    const plain = (v: MergeableValues) => {
      const out: { [k: string]: unknown } = {};
      for (const k in v) out[k] = (v as unknown as Cells)[k];
      return out as unknown as MergeableValues;
    };
    const overpainted = (v: Cells) => {
      ownLayerCells(v, 'overpaint');
      ValueCell.update(v.dOverpaint!, true);
    };
    const changes: [string, ((v: Cells) => void) | undefined][] = [
      ['none', undefined],
      ['a layer owned and written', overpainted],
      ['a layer owned, not written', (v) => ownLayerCells(v, 'overpaint')],
      ['an extra define', (v) => (v.dExtraForTest = ValueCell.create(1))],
      ['a member define', (v) => ValueCell.update(v.dColorType!, 'instance')],
    ];
    for (const [what, change] of changes) {
      for (const [sharedWhat, sharedChange] of changes) {
        const v = member(change),
          sh = shared(sharedChange);
        const expected = getMergeKey(plain(v)) === getMergeKey(sh);
        expect(sharesMergeKey(v, sh, true), `${what} against ${sharedWhat}`).toBe(expected);
      }
    }
  });
});

describe("a band's mode and fadeBy in the merge key", () => {
  const levels = (props: Partial<LodLevelsValue>, ranges = true) =>
    Object.assign(
      [
        [0, 20, 6, 1, 1],
        [20, Infinity, 0, 1, 1],
      ],
      { ranges, fade: 0.2, ...props },
    ) as unknown as LodLevelsValue;
  const key = (props: Partial<LodLevelsValue>, ranges = true) =>
    getMergeLodKey(ValueCell.create(levels(props, ranges)));

  it('keeps apart levels differing only in them, ranges and by pixel size alike', () => {
    for (const ranges of [true, false]) {
      const extra = ranges ? {} : { pixelSize: 1 };
      const base = key(extra, ranges);
      expect(key({ ...extra, fadeMode: 'dither', fadeBy: 'instance' }, ranges)).toBe(base);
      expect(key({ ...extra, fadeMode: 'none' }, ranges)).not.toBe(base);
      expect(key({ ...extra, fadeMode: 'size' }, ranges)).not.toBe(key({ ...extra, fadeMode: 'none' }, ranges));
      expect(key({ ...extra, fadeBy: 'group' }, ranges)).not.toBe(base);
      expect(key({ ...extra, fadeBy: 'fragment' }, ranges)).not.toBe(key({ ...extra, fadeBy: 'group' }, ranges));
    }
  });

  it("conforms a member's levels to the object's mode and fadeBy", () => {
    const to = levels({ fadeMode: 'none', fadeBy: 'fragment' });
    const conformed = conformLodLevels(levels({}, false), to);
    expect(conformed.fadeMode).toBe('none');
    expect(conformed.fadeBy).toBe('fragment');
    expect(conformed.fade).toBe(0.2);
  });
});
