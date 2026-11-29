/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A marker is a byte of bits: 1 highlight, 2 select, 4 the highlight's second tone (a mark's `secondary`, drawn in the
// renderer's `highlightSecondaryColor` where neither of the others is set). Statuses (a whole object's marker) are
// such bytes, 0–7, or -1 when mixed.

import { Interval } from '@molstar/core/data/int/interval';
import type { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { BitFlags } from './bit-flags.js';
import { assertUnreachable } from './type-helpers.js';

export enum MarkerAction {
  None = 0x0,
  Highlight = 0x1,
  RemoveHighlight = 0x2,
  Select = 0x4,
  Deselect = 0x8,
  Toggle = 0x10,
  Clear = 0x20,
  /** the highlight's second tone (bit 4) */
  HighlightSecondary = 0x40,
  RemoveHighlightSecondary = 0x80,
}

export type MarkerActions = BitFlags<MarkerAction>;
export namespace MarkerActions {
  export const is: (m: MarkerActions, f: MarkerAction) => boolean = BitFlags.has;

  export const All = (MarkerAction.Highlight |
    MarkerAction.RemoveHighlight |
    MarkerAction.HighlightSecondary |
    MarkerAction.RemoveHighlightSecondary |
    MarkerAction.Select |
    MarkerAction.Deselect |
    MarkerAction.Toggle |
    MarkerAction.Clear) as MarkerActions;
  export const Highlighting = (MarkerAction.Highlight |
    MarkerAction.RemoveHighlight |
    MarkerAction.HighlightSecondary |
    MarkerAction.RemoveHighlightSecondary |
    MarkerAction.Clear) as MarkerActions;
  export const Selecting = (MarkerAction.Select |
    MarkerAction.Deselect |
    MarkerAction.Toggle |
    MarkerAction.Clear) as MarkerActions;

  export function isReverse(a: MarkerAction, b: MarkerAction) {
    return (
      (a === MarkerAction.Highlight && b === MarkerAction.RemoveHighlight) ||
      (a === MarkerAction.RemoveHighlight && b === MarkerAction.Highlight) ||
      (a === MarkerAction.Select && b === MarkerAction.Deselect) ||
      (a === MarkerAction.Deselect && b === MarkerAction.Select) ||
      (a === MarkerAction.HighlightSecondary && b === MarkerAction.RemoveHighlightSecondary) ||
      (a === MarkerAction.RemoveHighlightSecondary && b === MarkerAction.HighlightSecondary) ||
      (a === MarkerAction.Toggle && b === MarkerAction.Toggle)
    );
  }

  /** Whether `a` may set a bit where none was (`Toggle` both sets and clears). */
  export function isAdding(a: MarkerAction): boolean {
    return (
      a === MarkerAction.Highlight ||
      a === MarkerAction.Select ||
      a === MarkerAction.HighlightSecondary ||
      a === MarkerAction.Toggle
    );
  }

  /** Whether `a` only clears bits. */
  export function isRemoving(a: MarkerAction): boolean {
    return (
      a === MarkerAction.RemoveHighlight ||
      a === MarkerAction.Deselect ||
      a === MarkerAction.RemoveHighlightSecondary ||
      a === MarkerAction.Clear
    );
  }
}

/** A marker's bits (0–7), or -1: mixed. */
export type MarkerStatus = -1 | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7;

/** The bit an action sets or clears (0 for `Toggle`, `Clear`, `None`). */
function markerBit(action: MarkerAction): number {
  switch (action) {
    case MarkerAction.Highlight:
    case MarkerAction.RemoveHighlight:
      return 1;
    case MarkerAction.Select:
    case MarkerAction.Deselect:
      return 2;
    case MarkerAction.HighlightSecondary:
    case MarkerAction.RemoveHighlightSecondary:
      return 4;
    default:
      return 0;
  }
}

export function setMarkerValue(array: Uint8Array, status: Exclude<MarkerStatus, -1>, count: number) {
  array.fill(status, 0, count);
}

export function applyMarkerActionAtPosition(array: Uint8Array, i: number, action: MarkerAction) {
  switch (action) {
    case MarkerAction.Highlight:
      array[i] |= 1;
      break;
    case MarkerAction.RemoveHighlight:
      array[i] &= ~1;
      break;
    case MarkerAction.Select:
      array[i] |= 2;
      break;
    case MarkerAction.Deselect:
      array[i] &= ~2;
      break;
    case MarkerAction.Toggle:
      array[i] ^= 2;
      break;
    case MarkerAction.Clear:
      array[i] = 0;
      break;
    case MarkerAction.HighlightSecondary:
      array[i] |= 4;
      break;
    case MarkerAction.RemoveHighlightSecondary:
      array[i] &= ~4;
      break;
  }
}

export function applyMarkerAction(array: Uint8Array, set: OrderedSet, action: MarkerAction) {
  if (action === MarkerAction.None) return false;

  if (Interval.is(set)) {
    const start = Interval.start(set);
    const end = Interval.end(set);
    const viewStart = (start + 3) >> 2;
    const viewEnd = viewStart + ((end - 4 * viewStart) >> 2);

    if (viewEnd <= viewStart) {
      // avoid edge cases with overlapping front/end intervals
      for (let i = start; i < end; ++i) {
        applyMarkerActionAtPosition(array, i, action);
      }
      return true;
    }

    const view = new Uint32Array(array.buffer, 0, array.buffer.byteLength >> 2);

    const frontStart = start;
    const frontEnd = Math.min(4 * viewStart, end);
    const backStart = Math.max(start, 4 * viewEnd);
    const backEnd = end;

    switch (action) {
      case MarkerAction.Highlight:
        for (let i = viewStart; i < viewEnd; ++i) view[i] |= 0x01010101;
        break;
      case MarkerAction.RemoveHighlight:
        for (let i = viewStart; i < viewEnd; ++i) view[i] &= ~0x01010101;
        break;
      case MarkerAction.Select:
        for (let i = viewStart; i < viewEnd; ++i) view[i] |= 0x02020202;
        break;
      case MarkerAction.Deselect:
        for (let i = viewStart; i < viewEnd; ++i) view[i] &= ~0x02020202;
        break;
      case MarkerAction.Toggle:
        for (let i = viewStart; i < viewEnd; ++i) view[i] ^= 0x02020202;
        break;
      case MarkerAction.Clear:
        for (let i = viewStart; i < viewEnd; ++i) view[i] = 0;
        break;
      case MarkerAction.HighlightSecondary:
        for (let i = viewStart; i < viewEnd; ++i) view[i] |= 0x04040404;
        break;
      case MarkerAction.RemoveHighlightSecondary:
        for (let i = viewStart; i < viewEnd; ++i) view[i] &= ~0x04040404;
        break;
      default:
        assertUnreachable(action);
    }

    for (let i = frontStart; i < frontEnd; ++i) {
      applyMarkerActionAtPosition(array, i, action);
    }

    for (let i = backStart; i < backEnd; ++i) {
      applyMarkerActionAtPosition(array, i, action);
    }
  } else {
    switch (action) {
      case MarkerAction.Highlight:
        for (let i = 0, il = set.length; i < il; ++i) array[set[i]] |= 1;
        break;
      case MarkerAction.RemoveHighlight:
        for (let i = 0, il = set.length; i < il; ++i) array[set[i]] &= ~1;
        break;
      case MarkerAction.Select:
        for (let i = 0, il = set.length; i < il; ++i) array[set[i]] |= 2;
        break;
      case MarkerAction.Deselect:
        for (let i = 0, il = set.length; i < il; ++i) array[set[i]] &= ~2;
        break;
      case MarkerAction.Toggle:
        for (let i = 0, il = set.length; i < il; ++i) array[set[i]] ^= 2;
        break;
      case MarkerAction.Clear:
        for (let i = 0, il = set.length; i < il; ++i) array[set[i]] = 0;
        break;
      case MarkerAction.HighlightSecondary:
        for (let i = 0, il = set.length; i < il; ++i) array[set[i]] |= 4;
        break;
      case MarkerAction.RemoveHighlightSecondary:
        for (let i = 0, il = set.length; i < il; ++i) array[set[i]] &= ~4;
        break;
      default:
        assertUnreachable(action);
    }
  }
  return true;
}

export interface MarkerInfo {
  /**
   * 0: none marked;
   * 1: all marked;
   * -1: unclear, need to be calculated
   */
  average: 0 | 1 | -1;
  /** All marked alike: their bits (0: none marked; 1 highlighted, 2 selected, 4 the second tone, or-ed); -1: mixed */
  status: MarkerStatus;
}

/** The outcome of `action` on every entry, from their status (`currentStatus`). */
export function getMarkerInfo(action: MarkerAction, currentStatus: MarkerStatus): MarkerInfo {
  if (action === MarkerAction.Clear) return { average: 0, status: 0 };
  if (action === MarkerAction.None) return { average: -1, status: -1 };
  if (currentStatus === -1) {
    // mixed: a bit set everywhere leaves all marked; one cleared or toggled, unclear
    const adds =
      action === MarkerAction.Highlight || action === MarkerAction.Select || action === MarkerAction.HighlightSecondary;
    return { average: adds ? 1 : -1, status: -1 };
  }
  let status: number;
  if (action === MarkerAction.Toggle) status = currentStatus ^ 2;
  else {
    const bit = markerBit(action);
    status = MarkerActions.isRemoving(action) ? currentStatus & ~bit : currentStatus | bit;
  }
  return { average: status === 0 ? 0 : 1, status: status as MarkerStatus };
}

/**
 * Assumes the action is applied to a partial set that is
 * neither the empty set nor the full set.
 */
export function getPartialMarkerAverage(action: MarkerAction, currentStatus: MarkerStatus) {
  switch (action) {
    case MarkerAction.Highlight:
    case MarkerAction.Select:
    case MarkerAction.HighlightSecondary:
      return 0.5;
    case MarkerAction.RemoveHighlight:
    case MarkerAction.Deselect:
    case MarkerAction.RemoveHighlightSecondary:
      if (currentStatus === -1) return -1;
      if (currentStatus === 0) return 0;
      // another bit everywhere: some marked still; only this bit, unclear
      return (currentStatus & ~markerBit(action)) !== 0 ? 0.5 : -1;
    case MarkerAction.Toggle:
      return currentStatus === -1 ? -1 : 0.5;
    case MarkerAction.Clear:
      return currentStatus === -1 ? -1 : currentStatus === 0 ? 0 : 0.5;
    case MarkerAction.None:
      return -1;
    default:
      assertUnreachable(action);
  }
}
