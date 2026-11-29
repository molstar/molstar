/**
 * Copyright (c) 2021-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { Interval } from '@molstar/core/data/int/interval';
import { SortedArray } from '@molstar/core/data/int/sorted-array';
import {
  applyMarkerAction,
  getMarkerInfo,
  getPartialMarkerAverage,
  MarkerAction,
  MarkerActions,
  type MarkerStatus,
} from '@molstar/core/util/marker-action';
import { getMarkersAverage } from '../marker-data.js';

describe('marker-data', () => {
  it('getMarkersAverage', () => {
    expect(getMarkersAverage(new Uint8Array([0, 0, 0, 0]), 3)).toBe(0);
    expect(getMarkersAverage(new Uint8Array([0, 0, 1, 0]), 3)).toBe(1 / 3);
    expect(getMarkersAverage(new Uint8Array([0, 0, 0, 0]), 4)).toBe(0);
    expect(getMarkersAverage(new Uint8Array([0, 0, 1, 0]), 4)).toBe(1 / 4);
  });

  it("getMarkersAverage counts every byte of the bits (a mark's tones 4 and 8 and their pairs: the word lookup)", () => {
    // long enough for the word path (the lookup of two bytes at a time)
    for (const v of [4, 5, 6, 7, 8, 9, 12, 15]) {
      const a = new Uint8Array(64);
      for (let i = 0; i < 64; i += 2) a[i] = v;
      expect(getMarkersAverage(a, 64)).toBe(0.5);
      a.fill(v);
      expect(getMarkersAverage(a, 64)).toBe(1);
    }
    const mixed = new Uint8Array(32);
    mixed.set([4, 0, 0, 7, 1, 2, 3, 5, 6, 0, 0, 0]);
    expect(getMarkersAverage(mixed, 32)).toBe(7 / 32);
  });
});

describe("marker actions: a mark's primary tone (bit 8)", () => {
  it('sets and clears bit 8 alone, beside the others; Clear clears it', () => {
    const a = new Uint8Array(40);
    a.fill(1, 0, 10);
    applyMarkerAction(a, Interval.ofBounds(3, 37), MarkerAction.MarkSecondary);
    expect(applyMarkerAction(a, Interval.ofBounds(2, 38), MarkerAction.MarkPrimary)).toBe(true);
    expect(Array.from(a.subarray(0, 4))).toEqual([1, 1, 9, 13]);
    expect([a[36], a[37], a[38]]).toEqual([12, 8, 0]);
    applyMarkerAction(a, Interval.ofBounds(0, 40), MarkerAction.RemoveHighlight);
    applyMarkerAction(a, Interval.ofBounds(0, 40), MarkerAction.UnmarkSecondary);
    expect([a[2], a[3], a[36]]).toEqual([8, 8, 8]);
    applyMarkerAction(a, SortedArray.ofSortedArray([3, 36]), MarkerAction.UnmarkPrimary);
    expect([a[2], a[3], a[36]]).toEqual([8, 0, 0]);
    applyMarkerAction(a, Interval.ofBounds(0, 40), MarkerAction.Clear);
    expect(a.every((v) => v === 0)).toBe(true);
  });

  it('statuses to 15; the partial average; a mark action, reversed by its removal', () => {
    expect(getMarkerInfo(MarkerAction.MarkPrimary, 0)).toEqual({ average: 1, status: 8 });
    expect(getMarkerInfo(MarkerAction.MarkSecondary, 8)).toEqual({ average: 1, status: 12 });
    expect(getMarkerInfo(MarkerAction.Highlight, 12)).toEqual({ average: 1, status: 13 });
    expect(getMarkerInfo(MarkerAction.Select, 13)).toEqual({ average: 1, status: 15 });
    expect(getMarkerInfo(MarkerAction.UnmarkPrimary, 15)).toEqual({ average: 1, status: 7 });
    expect(getMarkerInfo(MarkerAction.UnmarkPrimary, 8)).toEqual({ average: 0, status: 0 });
    expect(getMarkerInfo(MarkerAction.MarkPrimary, -1)).toEqual({ average: 1, status: -1 });
    expect(getPartialMarkerAverage(MarkerAction.MarkPrimary, 0)).toBe(0.5);
    expect(getPartialMarkerAverage(MarkerAction.UnmarkPrimary, 12)).toBe(0.5);
    expect(getPartialMarkerAverage(MarkerAction.UnmarkPrimary, 8)).toBe(-1);
    expect(MarkerActions.isReverse(MarkerAction.MarkPrimary, MarkerAction.UnmarkPrimary)).toBe(true);
    expect(MarkerActions.is(MarkerActions.Highlighting, MarkerAction.MarkPrimary)).toBe(true);
    expect(MarkerActions.isAdding(MarkerAction.MarkPrimary)).toBe(true);
    expect(MarkerActions.isRemoving(MarkerAction.UnmarkPrimary)).toBe(true);
  });
});

describe("marker actions: a mark's secondary tone (bit 4)", () => {
  it('sets and clears bit 4 alone, on an interval (the word path and its ends) and on a set', () => {
    const a = new Uint8Array(40);
    a.fill(1, 0, 10);
    a.fill(2, 10, 20);
    expect(applyMarkerAction(a, Interval.ofBounds(3, 37), MarkerAction.MarkSecondary)).toBe(true);
    expect(Array.from(a.subarray(0, 4))).toEqual([1, 1, 1, 5]);
    expect(a[12]).toBe(6);
    expect(a[36]).toBe(4);
    expect(a[37]).toBe(0);
    applyMarkerAction(a, Interval.ofBounds(0, 40), MarkerAction.RemoveHighlight);
    expect(a[3]).toBe(4);
    applyMarkerAction(a, Interval.ofBounds(0, 40), MarkerAction.UnmarkSecondary);
    expect(a[3]).toBe(0);
    expect(a[12]).toBe(2);
    applyMarkerAction(a, SortedArray.ofSortedArray([1, 12, 30]), MarkerAction.MarkSecondary);
    expect([a[1], a[12], a[30]]).toEqual([4, 6, 4]);
    applyMarkerAction(a, SortedArray.ofSortedArray([12]), MarkerAction.UnmarkSecondary);
    expect(a[12]).toBe(2);
    // `Clear` clears it
    applyMarkerAction(a, Interval.ofBounds(0, 40), MarkerAction.Clear);
    expect(a.every((v) => v === 0)).toBe(true);
  });

  it("getMarkerInfo: a whole object's status above 3 (the secondary tone with the others)", () => {
    const info = (a: MarkerAction, s: MarkerStatus) => getMarkerInfo(a, s);
    expect(info(MarkerAction.MarkSecondary, 0)).toEqual({ average: 1, status: 4 });
    expect(info(MarkerAction.Highlight, 4)).toEqual({ average: 1, status: 5 });
    expect(info(MarkerAction.Select, 5)).toEqual({ average: 1, status: 7 });
    expect(info(MarkerAction.RemoveHighlight, 7)).toEqual({ average: 1, status: 6 });
    expect(info(MarkerAction.Toggle, 6)).toEqual({ average: 1, status: 4 });
    expect(info(MarkerAction.UnmarkSecondary, 4)).toEqual({ average: 0, status: 0 });
    expect(info(MarkerAction.Clear, 7)).toEqual({ average: 0, status: 0 });
    expect(info(MarkerAction.MarkSecondary, -1)).toEqual({ average: 1, status: -1 });
    expect(info(MarkerAction.UnmarkSecondary, -1)).toEqual({ average: -1, status: -1 });
    // the others as before
    expect(info(MarkerAction.Highlight, 2)).toEqual({ average: 1, status: 3 });
    expect(info(MarkerAction.Deselect, 2)).toEqual({ average: 0, status: 0 });
  });

  it('getPartialMarkerAverage with statuses above 3', () => {
    expect(getPartialMarkerAverage(MarkerAction.MarkSecondary, 0)).toBe(0.5);
    // another bit everywhere: some marked still
    expect(getPartialMarkerAverage(MarkerAction.UnmarkSecondary, 5)).toBe(0.5);
    expect(getPartialMarkerAverage(MarkerAction.RemoveHighlight, 4)).toBe(0.5);
    expect(getPartialMarkerAverage(MarkerAction.Deselect, 6)).toBe(0.5);
    // only its bit: unclear
    expect(getPartialMarkerAverage(MarkerAction.UnmarkSecondary, 4)).toBe(-1);
    expect(getPartialMarkerAverage(MarkerAction.UnmarkSecondary, 0)).toBe(0);
    expect(getPartialMarkerAverage(MarkerAction.Clear, 4)).toBe(0.5);
  });

  it('is a highlighting action, reversed by its removal; adds and removes as the others', () => {
    expect(MarkerActions.is(MarkerActions.Highlighting, MarkerAction.MarkSecondary)).toBe(true);
    expect(MarkerActions.is(MarkerActions.Highlighting, MarkerAction.UnmarkSecondary)).toBe(true);
    expect(MarkerActions.is(MarkerActions.Selecting, MarkerAction.MarkSecondary)).toBe(false);
    expect(MarkerActions.isReverse(MarkerAction.MarkSecondary, MarkerAction.UnmarkSecondary)).toBe(true);
    expect(MarkerActions.isAdding(MarkerAction.MarkSecondary)).toBe(true);
    expect(MarkerActions.isRemoving(MarkerAction.UnmarkSecondary)).toBe(true);
    expect(MarkerActions.isRemoving(MarkerAction.Toggle)).toBe(false);
  });
});
