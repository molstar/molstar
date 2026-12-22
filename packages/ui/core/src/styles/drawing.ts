/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type CssColor, parseCssColor } from './color.js';

// Tokens for a drawing (styles §1.1): the theme's colors as numbers, for what CSS does not paint (a canvas, an image).
// Each call computes styles: read when the theme changes (`theme-change.ts`), kept between, never per frame.

/**
 * CSS colors as an element resolves them (its theme, its color scheme): any syntax the browser takes, a system color
 * and `light-dark()` too. Undefined where a value is no color, or no browser is there to resolve it.
 */
export function resolveColors(el: Element, values: readonly string[]): (CssColor | undefined)[] {
  const out = values.map(parseCssColor);
  const view = el.ownerDocument.defaultView;
  if (!view) return out;
  // What only the browser reads: the computed `color` of an element each, all written before any is read (one style
  // pass). In boxes, unseen and taking no room: without one `light-dark()` resolves as light whatever the scheme is.
  let box: HTMLElement | undefined;
  const asked: [at: number, probe: HTMLElement][] = [];
  values.forEach((value, i) => {
    if (out[i] || !value.trim()) return;
    const probe = el.ownerDocument.createElement('i');
    // mixed with nothing in sRGB: computed as `color(srgb …)`, whatever space the value is in
    probe.style.color = `color-mix(in srgb, ${value} 100%, transparent)`;
    if (!probe.style.color) return;
    if (!box) {
      box = el.ownerDocument.createElement('span');
      box.setAttribute('aria-hidden', 'true');
      box.style.cssText = 'position:absolute;width:0;height:0;overflow:hidden;visibility:hidden;pointer-events:none';
    }
    box.append(probe);
    asked.push([i, probe]);
  });
  if (!box) return out;
  el.append(box);
  for (const [i, probe] of asked) out[i] = parseCssColor(view.getComputedStyle(probe).color ?? '');
  box.remove();
  return out;
}

/** The custom properties `names` of an element, as their text (`''` where the CSS sets none). */
export function readTokens<N extends string>(el: Element, names: readonly N[]): Record<N, string> {
  const style = el.ownerDocument.defaultView?.getComputedStyle(el);
  return Object.fromEntries(names.map((n) => [n, style?.getPropertyValue(n).trim() ?? ''])) as Record<N, string>;
}

/** The custom properties `names` of an element, as colors: those the CSS sets to one. */
export function readTokenColors<N extends string>(el: Element, names: readonly N[]): Partial<Record<N, CssColor>> {
  const text = readTokens(el, names);
  const colors = resolveColors(
    el,
    names.map((n) => text[n]),
  );
  const out: Partial<Record<N, CssColor>> = {};
  names.forEach((n, i) => {
    const c = colors[i];
    if (c) out[n] = c;
  });
  return out;
}
