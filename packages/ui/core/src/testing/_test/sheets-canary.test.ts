// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The canary of the test setup's sheets (`flattenSheet` over the registry's `<style>`, `vitest.setup.ts`; dom § Tests:
// canaries): a computed style that only a flattened rule gives, read from the shell's own sheet as an app adopts it. A
// rule inside a layer (the shell's root clips: jsdom applies no rule in a layer) and a nested rule whose selector does
// not begin with `&` (a band's body under its edge: jsdom's parser refuses it). Why: a view's test that reads a
// computed style, and the axe helper that reads the shell's clip, see nothing when the flattening is off; this fails.

import { afterEach, describe, expect, it } from 'vitest';
import { classes as bands } from '../../shell/_generated/bands.module.css.js';
import { classes } from '../../shell/_generated/shell.module.css.js';
import { adoptStyles, releaseStyles } from '../../styles/registry.js';

afterEach(() => {
  releaseStyles(document);
  document.body.replaceChildren();
});

function element(className: string, parent: Element = document.body, data: Record<string, string> = {}) {
  const el = document.createElement('div');
  el.className = className;
  Object.assign(el.dataset, data);
  parent.append(el);
  return el;
}

describe('the registry’s sheet is applied flat in jsdom (its canary)', () => {
  it('a rule inside a layer: the shell’s root clips', () => {
    adoptStyles(document);
    expect(getComputedStyle(element(classes.shell)).overflow).toBe('hidden');
  });

  it('a rule under another element’s attributes: an upright band’s content', () => {
    adoptStyles(document);
    const left = element(bands.content, element('', document.body, { band: 'x', edge: 'left' }));
    expect(getComputedStyle(left).height).toBe('100%');
    // the nested rule only: nothing where no edge holds the body
    expect(getComputedStyle(element(bands.content)).height).not.toBe('100%');
  });
});
