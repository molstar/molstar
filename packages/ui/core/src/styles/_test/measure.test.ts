/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import {
  forgetFonts,
  MeasureCacheMax,
  measuredCount,
  measureText,
  measureTextOnce,
  textWidth,
  useMeasureContext,
} from '../measure.js';

// Text measured without a layout (styles §10, A middle cut): headless (no canvas) a per-size average advance; with a
// context (a counting stand-in here), measured once a string and kept, the least recently used dropped first.

let restore: (() => void) | undefined;
afterEach(() => {
  restore?.();
  restore = undefined;
});

/** A context that counts what it measures: a character 10 px. */
function counting() {
  const seen: string[] = [];
  const ctx = {
    font: '',
    measureText: (text: string) => {
      seen.push(text);
      return { width: 10 * [...text].length } as TextMetrics;
    },
  };
  restore = useMeasureContext(ctx);
  return seen;
}

describe('measureText', () => {
  it('headless: its characters times the size’s average advance, a wide one two', () => {
    restore = useMeasureContext(null);
    expect(measureText('abcd', 'sm')).toBeCloseTo(4 * 12 * 0.55);
    expect(measureText('abcd', 'md')).toBeCloseTo(4 * 14 * 0.55);
    expect(measureText('表示', 'sm')).toBeCloseTo(4 * 12 * 0.55);
    expect(measureText('', 'sm')).toBe(0);
  });

  it('measured once a string and size, then read from the cache', () => {
    const seen = counting();
    expect(measureText('abc')).toBe(30);
    expect(measureText('abc')).toBe(30);
    measureText('abc', 'md');
    expect(seen).toEqual(['abc', 'abc']);
  });

  it('at most 2,000 kept, the least recently used dropped first: a hit keeps its entry', () => {
    const seen = counting();
    measureText('kept');
    measureText('dropped');
    for (let i = 0; i < MeasureCacheMax - 2; i++) measureText(`item ${i}`);
    expect(measuredCount()).toBe(MeasureCacheMax);
    // a hit makes 'kept' the most recent: the next two new strings drop 'dropped' and the oldest item, never it
    measureText('kept');
    measureText('new 1');
    measureText('new 2');
    expect(measuredCount()).toBe(MeasureCacheMax);
    const before = seen.length;
    measureText('kept');
    expect(seen.length).toBe(before);
    measureText('dropped');
    expect(seen.length).toBe(before + 1);
  });

  it('in a shadow root, in the fonts its host has: the page’s own say nothing there', () => {
    const fonts: string[] = [];
    const ctx = {
      font: '',
      measureText(text: string) {
        fonts.push(this.font);
        return { width: text.length } as TextMetrics;
      },
    };
    restore = useMeasureContext(ctx);
    const host = document.body.appendChild(document.createElement('div'));
    // what a sheet's `:host` rule gives the host (jsdom applies none from a shadow root)
    host.style.setProperty('--msui-text-sm', '18px');
    host.style.setProperty('--msui-font-sans', 'Tahoma');
    const inner = host.attachShadow({ mode: 'open' }).appendChild(document.createElement('span'));
    measureText('abc', 'sm', inner);
    // a theme set inside the shadow root is the nearer one
    const themed = host.shadowRoot!.appendChild(document.createElement('div'));
    themed.setAttribute('data-msui-theme', 'dark');
    themed.style.setProperty('--msui-text-sm', '20px');
    measureText('abc', 'sm', themed.appendChild(document.createElement('span')));
    expect(fonts).toEqual(['18px Tahoma', expect.stringMatching(/^20px /)]);
    // the host's fonts changed, and forgotten at an element in it: read again
    host.style.setProperty('--msui-text-sm', '22px');
    forgetFonts(inner);
    measureText('abc', 'sm', inner);
    expect(fonts[2]).toBe('22px Tahoma');
    host.remove();
  });

  it('a string measured once is not kept', () => {
    const seen = counting();
    measureTextOnce('candidate');
    measureTextOnce('candidate');
    expect(seen).toEqual(['candidate', 'candidate']);
    expect(measuredCount()).toBe(0);
  });
});

describe('a width in characters', () => {
  it('counts what a line draws: a grapheme one, a wide character (CJK, fullwidth, emoji) two', () => {
    expect(textWidth('Text')).toBe(4);
    expect(textWidth('表示')).toBe(4);
    expect(textWidth('ＡＢ')).toBe(4);
    expect(textWidth('🧬')).toBe(2);
    expect(textWidth('👩‍🔬')).toBe(2);
    expect(textWidth('é')).toBe(1);
  });
});
