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

  it('a nested rule whose selector does not begin with `&`, in a layer: a band’s body under its edge', () => {
    adoptStyles(document);
    const top = element(classes.bandBody, element('', document.body, { edge: 'top' }));
    const left = element(classes.bandBody, element('', document.body, { edge: 'left' }));
    expect(getComputedStyle(top).overflowX).toBe('hidden');
    expect(getComputedStyle(left).overflowY).toBe('hidden');
    // the rule it nests in applies alone where no edge holds the body
    const alone = getComputedStyle(element(classes.bandBody));
    expect(alone.overflow).toBe('auto');
    expect(alone.overflowX).not.toBe('hidden');
  });
});
