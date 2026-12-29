/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { ValueCell } from '@molstar/core/util/value-cell';
import { TextureChanges } from '../renderable/texture-changes.js';
import { createDataArray, type TextureImage } from '../renderable/util.js';

function layer(count: number) {
  return ValueCell.create(createDataArray(count, 1, Uint8Array));
}

describe('texture changes', () => {
  it('hand out the ranges of the logged updates between two versions', () => {
    const cell = layer(10_000);
    const from = cell.ref.version;
    TextureChanges.update(cell, [100, 110]);
    TextureChanges.update(cell, [5000, 5001]);
    const n = cell.ref.value.count;
    expect(TextureChanges.get(cell.ref.value, from, cell.ref.version, n)).toEqual([100, 110, 5000, 5001]);
    // since the first update only
    expect(TextureChanges.get(cell.ref.value, from + 1, cell.ref.version, n)).toEqual([5000, 5001]);
  });

  it('upload all after an update not logged, or a whole change', () => {
    const cell = layer(10_000);
    const from = cell.ref.version;
    TextureChanges.update(cell, [100, 110]);
    ValueCell.update(cell, cell.ref.value);
    const n = 10_000;
    expect(TextureChanges.get(cell.ref.value, from, cell.ref.version, n)).toBeUndefined();
    const whole = cell.ref.version;
    TextureChanges.update(cell, undefined);
    expect(TextureChanges.get(cell.ref.value, whole, cell.ref.version, n)).toBeUndefined();
    // a new image of the cell (resized) has no log
    const next = cell.ref.version;
    ValueCell.update(cell, createDataArray(20_000, 1, Uint8Array));
    TextureChanges.update(cell, [0, 1]);
    expect(TextureChanges.get(cell.ref.value, next, cell.ref.version, n)).toBeUndefined();
  });

  it('upload the changes made without an update with the next update', () => {
    const cell = layer(10_000);
    const n = 10_000;
    const from = cell.ref.version;
    TextureChanges.defer(cell, [100, 110]);
    expect(cell.ref.version).toBe(from);
    TextureChanges.update(cell, [5000, 5001]);
    expect(TextureChanges.get(cell.ref.value, from, cell.ref.version, n)).toEqual([100, 110, 5000, 5001]);
    // pending once only
    const next = cell.ref.version;
    TextureChanges.update(cell, [7000, 7001]);
    expect(TextureChanges.get(cell.ref.value, next, cell.ref.version, n)).toEqual([7000, 7001]);
    // all of it changed meanwhile: the next update uploads all
    const all = cell.ref.version;
    TextureChanges.defer(cell, undefined);
    TextureChanges.defer(cell, [1, 2]);
    TextureChanges.update(cell, [3, 4]);
    expect(TextureChanges.get(cell.ref.value, all, cell.ref.version, n)).toBeUndefined();
  });

  it('grow an array: what it held at its place, its log kept, the ranges told alone uploaded', () => {
    const cell = ValueCell.create(createDataArray(10_000, 4, Uint8Array));
    const first = cell.ref.value;
    for (let i = 0; i < first.array.length; ++i) first.array[i] = 1 + (i % 251);
    const from = cell.ref.version;
    TextureChanges.update(cell, [10, 11]);
    TextureChanges.defer(cell, [2000, 2001]);
    TextureChanges.grow(cell, 30_000, 4, [10_000, 10_010]);
    const { value } = cell.ref;
    expect([value.count, value.hasRoom]).toEqual([30_000, true]);
    expect(value.array.length).toBeGreaterThanOrEqual(120_000);
    expect(Buffer.compare(value.array.subarray(0, 40_000), first.array.subarray(0, 40_000))).toBe(0);
    expect(value.array.subarray(40_000).every((v) => v === 0)).toBe(true);
    // the update logged of the array before it and the change noted meanwhile with it
    expect(TextureChanges.get(value, from, cell.ref.version)).toEqual([10, 11, 2000, 2001, 10_000, 10_010]);
    // none told: nothing to upload
    const next = cell.ref.version;
    TextureChanges.grow(cell, 60_000, 4, []);
    expect(cell.ref.version).toBeGreaterThan(next);
    expect(TextureChanges.get(cell.ref.value, next, cell.ref.version)).toEqual([]);
    // all of the array before it changed, not told yet: all of this one
    const all = cell.ref.version;
    TextureChanges.defer(cell, undefined);
    TextureChanges.grow(cell, 90_000, 4, [1, 2]);
    expect(TextureChanges.get(cell.ref.value, all, cell.ref.version)).toBeUndefined();
  });

  it('merge near ranges, the scattered across their smallest gaps, and upload all where filling much', () => {
    const n = 100_000;
    expect(TextureChanges.mergeRanges([10, 20, 30, 40, 1000, 1010], n)).toEqual([10, 40, 1000, 1010]);
    // every other group of a range: one range
    const alternate: number[] = [];
    for (let i = 0; i < 2000; i += 2) alternate.push(i, i + 1);
    expect(TextureChanges.mergeRanges(alternate, n)).toEqual([0, 1999]);
    // far apart, a few: each
    const scattered: number[] = [];
    for (let i = 0; i < 20; ++i) scattered.push(i * 1000, i * 1000 + 1);
    expect(TextureChanges.mergeRanges(scattered, n)).toEqual(scattered);
    // far apart, many: 64, merged across the smallest gaps (those within a group, 299, closed first)
    const many: number[] = [];
    for (let i = 0; i < 80; ++i) many.push(i * 1000, i * 1000 + 1, i * 1000 + 300, i * 1000 + 301);
    const merged = TextureChanges.mergeRanges(many, n)!;
    expect(merged.length).toBe(2 * 64);
    for (let k = 0; k < merged.length; k += 2) expect(merged[k + 1]).toBeGreaterThan(merged[k]);
    // every range still covered
    for (let k = 0; k < many.length; k += 2) {
      expect(merged.some((_, j) => j % 2 === 0 && merged[j] <= many[k] && many[k + 1] <= merged[j + 1])).toBe(true);
    }
    expect(TextureChanges.mergeSmallestGaps([0, 1, 10, 11, 100, 101], 2)).toEqual([0, 11, 100, 101]);
    // more than half: all
    expect(TextureChanges.mergeRanges([0, 60_000], n)).toBeUndefined();
  });

  it('clamp to the element count by default', () => {
    const cell = layer(1000);
    const from = cell.ref.version;
    TextureChanges.update(cell, [10, 20, 990, 2000]);
    expect(TextureChanges.get(cell.ref.value, from, cell.ref.version)).toEqual([10, 20, 990, 1000]);
  });
});

describe('texture changes, the rows of an image written in place', () => {
  function image(width: number, height: number) {
    const result: TextureImage<Uint8Array> = { array: new Uint8Array(width * height), width, height };
    return result;
  }

  it('advance its version and hand out the rows written since a version, merged', () => {
    const atlas = image(64, 100);
    TextureChanges.writeRows(atlas, 0, 10);
    expect(atlas.version).toBe(1);
    TextureChanges.writeRows(atlas, 0, 10);
    TextureChanges.writeRows(atlas, 10, 20);
    TextureChanges.writeRows(atlas, 30, 35);
    expect(atlas.version).toBe(4);
    expect(TextureChanges.getImageRows(atlas, 1, 4)).toEqual([0, 20, 30, 35]);
    expect(TextureChanges.getImageRows(atlas, 3, 4)).toEqual([30, 35]);
    // clamped to the image
    TextureChanges.writeRows(atlas, 95, 120);
    expect(TextureChanges.getImageRows(atlas, 4, 5)).toEqual([95, 100]);
  });

  it('hand out none where a version is not logged or much of the image is written', () => {
    const atlas = image(64, 100);
    TextureChanges.writeRows(atlas, 0, 10);
    // a write without rows (the version advanced by hand)
    atlas.version! += 1;
    TextureChanges.writeRows(atlas, 10, 20);
    expect(TextureChanges.getImageRows(atlas, 0, 3)).toBeUndefined();
    expect(TextureChanges.getImageRows(atlas, 2, 3)).toEqual([10, 20]);
    TextureChanges.writeRows(atlas, 20, 80);
    expect(TextureChanges.getImageRows(atlas, 3, 4)).toBeUndefined();
    // nothing in between, or an image never written
    expect(TextureChanges.getImageRows(atlas, 4, 4)).toBeUndefined();
    expect(TextureChanges.getImageRows(image(4, 4), 0, 1)).toBeUndefined();
  });
});
