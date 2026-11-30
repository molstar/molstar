/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @vitest-environment jsdom

// The page's signature (`pageSignature`): the layout check reloads a page whose popup pass changed it, so a pass never
// measures what an earlier one left (the Help remap flake). It must see a real change and ignore what a pass always does.

import { afterEach, describe, expect, it } from 'vitest';
import { pageSignature } from '../analyze.mjs';

const page = () => {
  document.body.innerHTML =
    '<div id="storybook-root"><button aria-haspopup="menu" aria-expanded="false">Keys</button><input value="a"><p>Undo</p></div>';
  return document.querySelector('#storybook-root');
};

afterEach(() => {
  document.body.innerHTML = '';
});

describe('pageSignature', () => {
  it("the same page, the same signature; the focus given back to a trigger and the check's own marks are no change", () => {
    const root = page();
    const before = pageSignature();
    const trigger = root.querySelector('button');
    trigger.setAttribute('data-layout-popup', '0');
    trigger.style.color = 'red';
    trigger.focus();
    expect(pageSignature()).toBe(before);
  });

  it('a change a pass leaves: a trigger still open, a recorder listening (new text), a field typed into, a menu left', () => {
    const root = page();
    const before = pageSignature();
    root.querySelector('button').setAttribute('aria-expanded', 'true');
    expect(pageSignature()).not.toBe(before);
    page();
    root.ownerDocument.querySelector('p').textContent = 'Press keys…';
    expect(pageSignature()).not.toBe(before);
    page();
    document.querySelector('input').value = 'ab';
    expect(pageSignature()).not.toBe(before);
    page();
    const menu = document.createElement('div');
    menu.setAttribute('role', 'menu');
    document.body.append(menu);
    expect(pageSignature()).not.toBe(before);
  });
});
