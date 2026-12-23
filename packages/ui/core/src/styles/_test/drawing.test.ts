// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { readTokenColors, readTokens, resolveColors } from '../drawing.js';

// Tokens as colors, over a computed style that answers as a browser does: a custom property's text with its `var()`s
// written out, a mix computed to `color(srgb …)`.

const props: Record<string, string> = {};
const mixes: Record<string, string> = {};
let reads = 0;
/** The style of the box the probes were read in. */
let box = '';
let root: HTMLElement;

beforeEach(() => {
  root = document.body.appendChild(document.createElement('div'));
  reads = 0;
  box = '';
  vi.spyOn(window, 'getComputedStyle').mockImplementation((el) => {
    reads++;
    const value = /^color-mix\(in srgb, (.*) 100%, transparent\)$/i.exec((el as HTMLElement).style.color)?.[1];
    if (value !== undefined) box = (el.parentElement as HTMLElement).style.cssText;
    return {
      getPropertyValue: (n: string) => props[n] ?? '',
      color: value === undefined ? 'rgb(9, 9, 9)' : (mixes[value] ?? ''),
    } as unknown as CSSStyleDeclaration;
  });
});

/** What the browser computes `value` to, under the text jsdom's style keeps it as. */
const computes = (value: string, color: string) => {
  const probe = document.createElement('i');
  probe.style.color = `color-mix(in srgb, ${value} 100%, transparent)`;
  mixes[/^color-mix\(in srgb, (.*) 100%, transparent\)$/i.exec(probe.style.color)![1]] = color;
};

afterEach(() => {
  for (const o of [props, mixes]) for (const k of Object.keys(o)) delete o[k];
  document.body.replaceChildren();
  vi.restoreAllMocks();
});

describe('colors for a drawing', () => {
  it('reads what is a color as written, the rest as the browser computes it, and leaves nothing behind', () => {
    computes('light-dark(red, blue)', 'color(srgb 0 0 1)');
    computes('light-dark(black, white)', 'color(srgb 1 1 1 / 0.5)');
    expect(resolveColors(root, ['#102030', 'light-dark(red, blue)', 'bad', '', 'light-dark(black, white)'])).toEqual([
      [0x102030, 1],
      [0x0000ff, 1],
      undefined,
      undefined,
      [0xffffff, 0.5],
    ]);
    expect(root.childElementCount).toBe(0);
  });

  it('reads in a box, hidden and taking no room: without one `light-dark()` is light in a dark theme too', () => {
    resolveColors(root, ['light-dark(red, blue)']);
    expect(box).not.toContain('display');
    for (const rule of ['visibility: hidden', 'width: 0', 'position: absolute']) expect(box).toContain(rule);
  });

  it('asks the browser nothing for colors it reads itself', () => {
    resolveColors(root, ['#fff', 'rgb(1 2 3)']);
    expect(reads).toBe(0);
  });

  it('tokens: the ones the CSS sets, by name; one it does not set, or to no color, is left out', () => {
    props['--msui-bg'] = ' #000 ';
    props['--msui-line'] = 'color-mix(in oklab, #000, #fff 14%)';
    props['--app-font'] = 'serif';
    computes(props['--msui-line'], 'color(srgb 0.2 0.2 0.2)');
    expect(readTokenColors(root, ['--msui-bg', '--msui-line', '--app-mark'])).toEqual({
      '--msui-bg': [0, 1],
      '--msui-line': [0x333333, 1],
    });
    expect(readTokens(root, ['--app-font', '--app-mark'])).toEqual({ '--app-font': 'serif', '--app-mark': '' });
  });
});
