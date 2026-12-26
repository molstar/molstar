/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The announcer (dom §7): one region a politeness per container (an open modal the caller is in, else the body), made
// at the call; changed only in its frame work, a node a message; a repeat said once while any caller lives.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { announcerRegion } from '../../testing/announcer.js';
import { AnnouncerAttribute, announce, flushAnnouncements } from '../announce.js';
import { FrameState } from '../frame.js';
import { DomHost } from '../host.js';
import { createRoot } from '../scope.js';
import { effect } from '../watch.js';

// Frames run by hand.
const host = DomHost.requestAnimationFrame;
let frames: ((t: number) => void)[] = [];
const tick = () => {
  for (const f of frames.splice(0)) f(0);
};
beforeEach(() => {
  // what another file asked for and never framed is not this file's
  flushAnnouncements();
  document.body.innerHTML = '';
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
  it('one polite region per document, made at the call, hidden, written in the next frame', () => {
    expect(announcerRegion()).toBeUndefined();
    announce('3 selected');
    const region = announcerRegion()!;
    expect(region.getAttribute('role')).toBe('status');
    expect(region.getAttribute('aria-live')).toBe('polite');
    expect(region.getAttribute(AnnouncerAttribute)).toBe('polite');
    // (absolute after the body's end, it made a page one screen high scroll by its 1 px)
    expect(region.style.position).toBe('fixed');
    expect(region.style.top).toBe('0px');
    expect(region.style.clipPath).toBe('inset(50%)');
    expect(region.parentElement).toBe(document.body);
    // the region is there before its words
    expect(region.textContent).toBe('');
    tick();
    expect(lines(region)).toEqual(['3 selected']);
    announce('4 selected');
    // changed only in the frame work: the last words stay until it
    expect(lines(region)).toEqual(['3 selected']);
    tick();
    expect(document.querySelectorAll(`[${AnnouncerAttribute}]`)).toHaveLength(1);
    expect(lines(region)).toEqual(['4 selected']);
  });

  it('the same words again are said again: a new node', () => {
    announce('Moved');
    tick();
    const region = announcerRegion()!;
    const first = region.firstElementChild;
    announce('Moved');
    tick();
    expect(lines(region)).toEqual(['Moved']);
    expect(region.firstElementChild).not.toBe(first);
  });

  it('an announce from a frame-lane effect after the write waits a frame, never wiping what was written', () => {
    const moved = new FrameState(0);
    createRoot(() => effect(moved, (n) => n && announce(`Step ${n}`)));
    announce('Loaded');
    moved.offer(1);
    // one tick: the announcer's frame work (a frame callback) runs before the frame states publish
    tick();
    expect(lines(announcerRegion())).toEqual(['Loaded']);
    tick();
    expect(lines(announcerRegion())).toEqual(['Step 1']);
  });

  it('several calls in a frame are said together, a repeat in it once (trimmed); empty words say nothing', () => {
    announce('Copied');
    announce('');
    announce('  ');
    announce('3 selected');
    // a model's repeat (a trailing no-break space) and another part's same words: once
    announce('Copied ');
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

  it('while a modal is open, every caller is heard in the topmost one; `from` picks the document and shadow roots', () => {
    const outside = document.createElement('button');
    document.body.append(outside);
    // no modal: the body's region
    announce('Ready', { from: outside });
    tick();
    expect(lines(announcerRegion())).toEqual(['Ready']);
    const modal = document.createElement('div');
    modal.setAttribute('role', 'dialog');
    modal.setAttribute('aria-modal', 'true');
    const box = document.createElement('input');
    modal.append(box);
    document.body.append(modal);
    // inside it, outside it, or no element: the modal's region (one a politeness), the body's untouched
    announce('3 results', { from: box });
    announce('Saved the session', { from: outside });
    announce('2 selected');
    tick();
    const inside = announcerRegion('polite', modal)!;
    expect(inside.parentElement).toBe(modal);
    expect(lines(inside)).toEqual(['3 results', 'Saved the session', '2 selected']);
    expect(lines(announcerRegion())).toEqual(['Ready']);
    // a `show()` dialog is no modal; a `showModal` one (the top layer, `:modal`) wins over any in tree order
    const dialog = document.createElement('dialog');
    dialog.setAttribute('open', '');
    document.body.prepend(dialog);
    announce('Exported', { from: box });
    tick();
    expect(announcerRegion('polite', dialog)).toBeUndefined();
    expect(lines(inside)).toEqual(['Exported']);
    const matches = dialog.matches.bind(dialog);
    vi.spyOn(dialog, 'matches').mockImplementation((s) => s === ':modal' || matches(s));
    announce('Exported', { from: box });
    tick();
    expect(lines(announcerRegion('polite', dialog))).toEqual(['Exported']);
    dialog.remove();
    // an app in a shadow root: its own open modal, searched first from inside the root
    const shadowHost = document.createElement('div');
    const shadow = shadowHost.attachShadow({ mode: 'open' });
    const own = document.createElement('div');
    own.setAttribute('aria-modal', 'true');
    const button = document.createElement('button');
    own.append(button);
    shadow.append(own);
    document.body.append(shadowHost);
    announce('Moved', { from: button });
    tick();
    expect(lines(announcerRegion('polite', own))).toEqual(['Moved']);
    // the modal closes before the frame: its words, asked just before, go where the rule sends them now (the body)
    shadowHost.remove();
    announce('Closed', { from: outside });
    modal.remove();
    tick();
    expect(lines(announcerRegion())).toEqual(['Closed']);
  });

  it('a modal counts only while shown and live: not hidden, not display:none, not inert nor in an inert part (closing)', () => {
    const modal = (setup: (el: HTMLElement) => void) => {
      const el = document.createElement('div');
      el.setAttribute('aria-modal', 'true');
      setup(el);
      document.body.append(el);
      return el;
    };
    const live = modal(() => {});
    const skipped = [
      modal((el) => el.setAttribute('hidden', '')),
      modal((el) => (el.style.display = 'none')),
      // a closing modal: `Show`'s fade keeps it on screen, inert
      modal((el) => el.setAttribute('inert', '')),
    ];
    const inInert = document.createElement('div');
    inInert.setAttribute('inert', '');
    inInert.append(modal(() => {}));
    document.body.append(inInert);
    announce('Saved');
    tick();
    expect(lines(announcerRegion('polite', live))).toEqual(['Saved']);
    for (const el of [...skipped, inInert.firstElementChild!]) expect(announcerRegion('polite', el)).toBeUndefined();
    // the live one closes (inert while it fades) before the frame: the words go to the body
    announce('Moved');
    live.setAttribute('inert', '');
    tick();
    // the body's region made by the frame work: its words a frame later, so they are read
    expect(lines(announcerRegion())).toEqual([]);
    tick();
    expect(lines(announcerRegion())).toEqual(['Moved']);
  });

  it('the same words, assertive and polite, are both said, each in its region; a hidden tab keeps them once', () => {
    announce('Could not save', { politeness: 'assertive' });
    announce('Could not save');
    tick();
    expect(lines(announcerRegion('assertive'))).toEqual(['Could not save']);
    expect(lines(announcerRegion())).toEqual(['Could not save']);
    // no frame runs (a hidden tab): one pending message, its owner once, however often it is asked
    // (an owner that counts how often it is asked whether it is alive: once a call, and once at the frame)
    let reads = 0;
    let gone = false;
    const owner = {
      get disposed() {
        reads++;
        return gone;
      },
    };
    for (let i = 0; i < 1000; i++) announce('Step', { scope: owner });
    gone = true;
    reads = 0;
    tick();
    expect(reads).toBe(1);
    expect(lines(announcerRegion())).toEqual(['Could not save']);
  });

  it('a repeat is said while any of its callers lives; nothing for a disposed scope', () => {
    let gone = () => {};
    createRoot((dispose) => {
      gone = dispose;
      announce('Loading');
    });
    gone();
    tick();
    expect(lines(announcerRegion())).toEqual([]);
    // a call in a disposed scope: nothing
    createRoot((dispose) => {
      dispose();
      announce('Late');
    });
    tick();
    expect(lines(announcerRegion())).toEqual([]);
    // two callers of the same words, the latest gone by the frame: the first still there says it
    let second = () => {};
    createRoot(() => announce('Moved'));
    createRoot((dispose) => {
      second = dispose;
      announce('Moved');
    });
    second();
    tick();
    expect(lines(announcerRegion())).toEqual(['Moved']);
  });

  it('a region removed (the document emptied) is made again; `flushAnnouncements` runs the frame work now', () => {
    announce('One');
    flushAnnouncements();
    expect(lines(announcerRegion())).toEqual(['One']);
    document.body.innerHTML = '';
    announce('Two');
    flushAnnouncements();
    expect(lines(announcerRegion())).toEqual(['Two']);
  });
});
