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
  return resolveAll([{ el, values }])[0];
}

/** `resolveColors` for several elements in one style pass: every probe put in, then every color read. */
function resolveAll(asks: readonly { el: Element; values: readonly string[] }[]): (CssColor | undefined)[][] {
  const out = asks.map((a) => a.values.map(parseCssColor));
  const boxes: HTMLElement[] = [];
  const asked: [set: number, at: number, probe: HTMLElement][] = [];
  asks.forEach(({ el, values }, set) => {
    const doc = el.ownerDocument;
    if (!doc.defaultView) return;
    // what only the browser reads: the computed `color` of an element each
    let box: HTMLElement | undefined;
    values.forEach((value, i) => {
      if (out[set][i] || !value.trim()) return;
      const probe = doc.createElement('i');
      // mixed with nothing in sRGB: computed as `color(srgb …)`, whatever space the value is in
      probe.style.color = `color-mix(in srgb, ${value} 100%, transparent)`;
      if (!probe.style.color) return;
      if (!box) {
        // A box, unseen and taking no room: without one `light-dark()` resolves as light whatever the scheme is. Not
        // adjusted under forced colors: each color would be the system's text.
        box = doc.createElement('span');
        box.setAttribute('aria-hidden', 'true');
        box.style.cssText =
          'position:absolute;width:0;height:0;overflow:hidden;visibility:hidden;pointer-events:none;forced-color-adjust:none';
      }
      box.append(probe);
      asked.push([set, i, probe]);
    });
    if (!box) return;
    el.append(box);
    boxes.push(box);
  });
  for (const [set, i, probe] of asked)
    out[set][i] = parseCssColor(probe.ownerDocument.defaultView!.getComputedStyle(probe).color ?? '');
  for (const box of boxes) box.remove();
  return out;
}

/** The custom properties `names` of an element, as their text (`''` where the CSS sets none). */
export function readTokens<N extends string>(el: Element, names: readonly N[]): Record<N, string> {
  const style = el.ownerDocument.defaultView?.getComputedStyle(el);
  return Object.fromEntries(names.map((n) => [n, style?.getPropertyValue(n).trim() ?? ''])) as Record<N, string>;
}

/**
 * A length token's text in px, as the element has it: `6px`, a bare `0`, or what only the browser computes (`0.5rem`,
 * `calc(…)`). Undefined where it is no length.
 */
export function lengthPx(el: Element, value: string): number | undefined {
  const px = /^(\d*\.?\d+)(px)?$/.exec(value.trim());
  if (px) return px[2] || +px[1] === 0 ? +px[1] : undefined;
  const doc = el.ownerDocument;
  if (!value.trim() || !doc.defaultView) return undefined;
  const probe = doc.createElement('i');
  probe.setAttribute('aria-hidden', 'true');
  probe.style.cssText = 'position:absolute;visibility:hidden;height:0;box-sizing:content-box;padding:0;border:0';
  probe.style.width = value;
  if (!probe.style.width || /%|auto|content/.test(value)) return undefined;
  el.append(probe);
  const read = Number.parseFloat(doc.defaultView.getComputedStyle(probe).width);
  probe.remove();
  return read >= 0 ? read : undefined;
}

/** Tokens as an element has them. */
export interface TokenValues<N extends string = string> {
  /** Each as its text (`''` where the CSS sets none): a font, a number. */
  readonly text: Readonly<Record<N, string>>;
  /** Those that are a color. */
  readonly colors: Readonly<Partial<Record<N, CssColor>>>;
}

/**
 * The custom properties `names` of an element, as text and as colors. A name that is no custom property is a CSS color
 * itself (`CanvasText`): resolved with them, in the same style pass.
 */
export function readTokenValues<N extends string>(el: Element, names: readonly N[]): TokenValues<N> {
  return readAllTokenValues([{ el, names }])[0];
}

/** `readTokenValues` for several elements at once, in as many style passes as one takes. */
export function readAllTokenValues<N extends string>(
  asks: readonly { readonly el: Element; readonly names: readonly N[] }[],
): TokenValues<N>[] {
  const texts = asks.map(({ el, names }) => {
    const text = readTokens(el, names);
    for (const n of names) if (!n.startsWith('--')) text[n] = n;
    return text;
  });
  const colors = resolveAll(asks.map(({ el, names }, i) => ({ el, values: names.map((n) => texts[i][n]) })));
  return asks.map(({ names }, i) => {
    const out: Partial<Record<N, CssColor>> = {};
    names.forEach((n, k) => {
      const c = colors[i][k];
      if (c) out[n] = c;
    });
    return { text: texts[i], colors: out };
  });
}

/** The custom properties `names` of an element, as colors: those the CSS sets to one. */
export function readTokenColors<N extends string>(el: Element, names: readonly N[]): Partial<Record<N, CssColor>> {
  return readTokenValues(el, names).colors;
}
