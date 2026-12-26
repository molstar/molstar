/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { location, locationsEqual } from '@molstar/seq-core/query';
import { DefaultSeqViewerSpec } from '@molstar/seq-viewer/default-spec';
import { createSeqViewer, type SeqViewer } from '@molstar/seq-viewer/viewer';
import { DomHost } from '@molstar/ui/dom';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { type ItemsLink, itemsSpec, linkItems, Section, Sequence } from '../compose.js';

// The host link's story, headless on a fake clock, composed as the story composes it (compose.ts): the short sequence
// in Seq*, the host's list of items, `linkHost` through the host's map. The items' ranges are the independent witness;
// the look of the list is not tested, what crosses is.

const pointer = { pointer: true };
const onSeq = (...ranges: number[]) => location({ parts: [{ system: Sequence, ranges }] });

let viewer: SeqViewer | undefined;
let link: ItemsLink | undefined;
let restore: (() => void) | undefined;

beforeAll(async () => {
  const v = createSeqViewer({ ...DefaultSeqViewerSpec(), ui: undefined });
  v.resize(1200);
  await v.load(itemsSpec());
  await v.settle();
  viewer = v;
});
afterAll(() => viewer?.retire());
afterEach(() => {
  link?.dispose();
  link = undefined;
  viewer?.hover.clear(pointer);
  viewer?.selection.clear();
  restore?.();
  restore = undefined;
});

/** The story's clock: timers faked, a frame a timer 16 ms on. */
function open() {
  vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout', 'Date', 'performance'] });
  const raf = DomHost.requestAnimationFrame;
  DomHost.requestAnimationFrame = (fn) => {
    setTimeout(() => fn(performance.now()), 16);
  };
  restore = () => {
    DomHost.requestAnimationFrame = raf;
    vi.useRealTimers();
  };
  link = linkItems(viewer!);
  return { v: viewer!, host: link.host, log: link.log };
}

const hover = (v: SeqViewer, position: number) =>
  v.hover.set({ section: Section, system: Sequence, position }, pointer);

describe('Hover and select', () => {
  it('a position where items 1 and 2 overlap lights both in the list; one of item 4 lights it alone', () => {
    const { v, host, log } = open();
    hover(v, 6);
    expect(host.lit.value).toEqual(['item-1', 'item-2']);
    hover(v, 24);
    expect(host.lit.value).toEqual(['item-4']);
    hover(v, 15);
    expect(host.lit.value).toEqual([]);
    expect(log.value).toEqual(['→ highlight Item 1, Item 2', '→ highlight Item 4', '→ highlight nothing']);
  });

  it('an item of two ranges hovered in the list lights both in Seq*, and is never sent back', () => {
    const { v, host, log } = open();
    host.hover('item-3');
    expect(locationsEqual(v.hover.location()!, onSeq(17, 21, 30, 34))).toBe(true);
    host.hover(null);
    expect(v.hover.active).toBe(false);
    expect(log.value).toEqual(['← hover Item 3', '← hover nothing']);
  });

  it('a selection in Seq* reaches the list once a frame; one in the list reaches Seq*, not sent back', async () => {
    const { v, host, log } = open();
    const loc = onSeq(1, 4);
    v.selection.set({ elements: v.selection.value.value.elements, location: loc, shown: loc });
    expect(host.selected.value).toEqual([]);
    await vi.advanceTimersByTimeAsync(16);
    expect(host.selected.value).toEqual(['item-1']);
    // item 1's range reads back as items 1 and 2: still the list's own, never sent back
    host.click('item-1');
    host.click('item-3', true);
    await vi.advanceTimersByTimeAsync(600);
    expect(locationsEqual(v.selection.value.value.shown, onSeq(0, 8, 17, 21, 30, 34))).toBe(true);
    expect(log.value).toEqual(['→ select Item 1', '← select Item 1', '← select Item 1, Item 3']);
  });

  it('the link’s end puts out its highlight; the list keeps its selection', async () => {
    const { v, host } = open();
    hover(v, 6);
    const loc = onSeq(24, 25);
    v.selection.set({ elements: v.selection.value.value.elements, location: loc, shown: loc });
    await vi.advanceTimersByTimeAsync(16);
    expect(host.selected.value).toEqual(['item-4']);
    link!.dispose();
    link = undefined;
    expect(host.lit.value).toEqual([]);
    expect(host.selected.value).toEqual(['item-4']);
  });
});
