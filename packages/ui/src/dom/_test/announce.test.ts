/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The announcer (dom §7): one live region a politeness per document, made on first use; the words written in the next
// frame, a repeat said again; nothing said for a disposed scope.

import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import { AnnouncerAttribute, announce, announcerRegion, flushAnnouncements } from '../announce.js';
import { DomHost } from '../host.js';
import { createRoot } from '../scope.js';

// Frames run by hand.
const host = DomHost.requestAnimationFrame;
let frames: ((t: number) => void)[] = [];
const tick = () => {
  for (const f of frames.splice(0)) f(0);
};
beforeEach(() => {
  frames = [];
  DomHost.requestAnimationFrame = (f) => {
    frames.push(f);
  };
});
afterEach(() => {
  flushAnnouncements();
  DomHost.requestAnimationFrame = host;
  document.body.innerHTML = '';
});

/** The messages a region holds, a node each. */
const lines = (el: HTMLElement | undefined) => [...(el?.children ?? [])].map((c) => c.textContent);

describe('announce', () => {
  it('one polite region per document, made on first use, hidden, written in the next frame', () => {
    expect(announcerRegion()).toBeUndefined();
    announce('3 selected');
    const region = announcerRegion()!;
    expect(region.getAttribute('role')).toBe('status');
    expect(region.getAttribute('aria-live')).toBe('polite');
    expect(region.getAttribute(AnnouncerAttribute)).toBe('polite');
    expect(region.style.position).toBe('absolute');
    expect(region.style.clipPath).toBe('inset(50%)');
    expect(region.parentElement).toBe(document.body);
    // the region is there before its words
    expect(region.textContent).toBe('');
    tick();
    expect(lines(region)).toEqual(['3 selected']);
    announce('4 selected');
    tick();
    expect(document.querySelectorAll(`[${AnnouncerAttribute}]`)).toHaveLength(1);
    expect(lines(region)).toEqual(['4 selected']);
  });

  it('the same words again are said again: emptied now, a new node in the frame', () => {
    announce('Moved');
    tick();
    const region = announcerRegion()!;
    const first = region.firstElementChild;
    announce('Moved');
    expect(region.textContent).toBe('');
    tick();
    expect(lines(region)).toEqual(['Moved']);
    expect(region.firstElementChild).not.toBe(first);
  });

  it('several calls in a frame are said together, a repeat in it once (trimmed); empty words say nothing', () => {
    announce('Copied');
    announce('');
    announce(' \u00a0');
    announce('3 selected');
    // a model's repeat (a trailing no-break space) and another part's same words: once
    announce('Copied\u00a0');
    tick();
    expect(lines(announcerRegion())).toEqual(['Copied', '3 selected']);
  });

  it('assertive by name: a region of its own, an alert', () => {
    announce('Could not save', { politeness: 'assertive' });
    announce('Saved draft');
    tick();
    const alert = announcerRegion('assertive')!;
    expect(alert.getAttribute('role')).toBe('alert');
    expect(alert.getAttribute('aria-live')).toBe('assertive');
    expect(lines(alert)).toEqual(['Could not save']);
    expect(lines(announcerRegion())).toEqual(['Saved draft']);
  });

  it('nothing is said for a disposed scope, also one disposed before the frame', () => {
    let gone = () => {};
    createRoot((dispose) => {
      gone = dispose;
      announce('Loading');
    });
    gone();
    tick();
    expect(lines(announcerRegion())).toEqual([]);
    // a call in it after: nothing, not even the region emptied
    announce('Ready');
    tick();
    createRoot((dispose) => {
      dispose();
      announce('Late');
    });
    tick();
    expect(lines(announcerRegion())).toEqual(['Ready']);
    // a repeat in a frame is said for its latest caller: the first one gone by the frame says it still
    createRoot((dispose) => {
      announce('Moved');
      dispose();
    });
    announce('Moved');
    tick();
    expect(lines(announcerRegion())).toEqual(['Moved']);
  });

  it('a region removed (the document emptied) is made again; `flushAnnouncements` writes now', () => {
    announce('One');
    flushAnnouncements();
    expect(lines(announcerRegion())).toEqual(['One']);
    document.body.innerHTML = '';
    announce('Two');
    flushAnnouncements();
    expect(lines(announcerRegion())).toEqual(['Two']);
  });
});
