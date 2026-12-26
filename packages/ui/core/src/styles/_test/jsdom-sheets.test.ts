// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// jsdom refuses a nested rule whose selector does not begin with `&` and applies no rule inside a layer: the test setup
// writes the registry's sheet flat where a `<style>` takes it (`vitest.setup.ts`), so the document holds every rule.

import { afterEach, describe, expect, it, vi } from 'vitest';
import { classes } from '../../components/tabs/_generated/tabs.module.css.js';
import '../base.js';
import { adoptStyles, releaseStyles } from '../registry.js';

afterEach(() => {
  releaseStyles(document);
  document.body.replaceChildren();
});

const registrySheet = () => document.querySelector<HTMLStyleElement>('style[data-msui-styles]')!.sheet!;
const rules = () => [...registrySheet().cssRules].filter((r): r is CSSStyleRule => r instanceof CSSStyleRule);

describe('the registry’s sheet in jsdom', () => {
  it('is parsed whole, its nested rules whose selector does not begin with `&` among them, with no warning', () => {
    const spy = vi.spyOn(console, 'error').mockImplementation(() => {});
    adoptStyles(document);
    const list = document.createElement('div');
    list.className = classes.list;
    const host = document.createElement('div');
    host.dataset.narrow = '';
    host.append(list);
    document.body.append(host);
    // the rule `[data-narrow] > &`, nested in the list's own: it selects it in this host
    const selecting = rules().filter((r) => r.selectorText.startsWith('[data-narrow]') && list.matches(r.selectorText));
    expect(selecting).toHaveLength(1);
    expect(selecting[0].style.getPropertyValue('display')).toBe('none');
    expect(spy.mock.calls.map(String).filter((m) => m.includes('Could not parse CSS stylesheet'))).toEqual([]);
  });

  it('holds the rules of its layers, which jsdom would not apply inside the layer', () => {
    adoptStyles(document);
    const own = rules().find((r) => r.selectorText === `.${classes.list}`);
    expect(own?.style.getPropertyValue('display')).toBe('flex');
  });
});

it('a shadow root’s `@property` rules go into its document, once, and nothing else of its styles does', () => {
  // (jsdom has no constructed sheets: stood in, as a browser has them)
  class Sheet {
    text = '';
    replaceSync(text: string) {
      this.text = text;
    }
  }
  vi.stubGlobal('CSSStyleSheet', Sheet);
  const doc = document as unknown as { adoptedStyleSheets?: Sheet[] };
  doc.adoptedStyleSheets = [];
  const shadows = [0, 1].map(() => document.createElement('div').attachShadow({ mode: 'open' }));
  try {
    for (const s of shadows) adoptStyles(s);
    expect(doc.adoptedStyleSheets).toHaveLength(1);
    const { text } = doc.adoptedStyleSheets[0];
    expect(text).toMatch(/^@property --/);
    expect(text.replace(/@property [^{]+\{[^}]*\}/g, '').trim()).toBe('');
  } finally {
    for (const s of shadows) releaseStyles(s);
    delete doc.adoptedStyleSheets;
  }
});
