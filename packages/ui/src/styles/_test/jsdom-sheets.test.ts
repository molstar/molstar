// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// jsdom refuses a nested rule whose selector does not begin with `&` and applies no rule inside a layer: the test setup
// writes the registry's sheet flat where a `<style>` takes it (`vitest.setup.ts`), so the document holds every rule.

import { afterEach, describe, expect, it, vi } from 'vitest';
import { classes } from '../../components/logo/_generated/wordmark.module.css.js';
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
    const flash = document.createElement('div');
    flash.className = classes.flash;
    const host = document.createElement('div');
    host.dataset.flash = 'often';
    host.append(flash);
    document.body.append(host);
    // the rule `[data-flash="often"] > &`, nested in the flash's own: it selects the flash in this host
    const selecting = rules().filter(
      (r) => r.selectorText.startsWith('[data-flash="often"]') && flash.matches(r.selectorText),
    );
    expect(selecting).toHaveLength(1);
    expect(selecting[0].style.getPropertyValue('animation')).toContain('flash-often');
    expect(spy.mock.calls.map(String).filter((m) => m.includes('Could not parse CSS stylesheet'))).toEqual([]);
  });

  it('holds the rules of its layers, which jsdom would not apply inside the layer', () => {
    adoptStyles(document);
    const own = rules().find((r) => r.selectorText === `.${classes.wordmark}`);
    expect(own?.style.getPropertyValue('display')).toBe('block');
  });
});
