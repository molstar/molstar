/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @vitest-environment jsdom

// The page's signature (`pageSignature`): the layout check reloads a page whose popup pass changed it, so a pass never
// measures what an earlier one left (the Help remap flake). It must see a real change and ignore what a pass always does.

import { afterEach, describe, expect, it } from 'vitest';
import { pageSignature, withinBudget } from '../analyze.mjs';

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

describe('pageSignature: hover and notices', () => {
  it('a tooltip shown, a status line notice and a closed trigger given aria-expanded=false are no change', () => {
    document.body.innerHTML =
      '<div id="storybook-root"><button aria-haspopup="menu">Keys</button><div class="msui-status-status-line-status"></div></div>';
    const before = pageSignature();
    const root = document.querySelector('#storybook-root');
    const tip = document.createElement('div');
    tip.setAttribute('role', 'tooltip');
    tip.textContent = 'More';
    root.append(tip);
    root.querySelector('button').setAttribute('aria-expanded', 'false');
    root.querySelector('.msui-status-status-line-status').innerHTML = '<span>Loaded</span>';
    expect(pageSignature()).toBe(before);
  });

  it('the lines are given on request', () => {
    page();
    expect(pageSignature(true).some((l) => l.includes('Keys'))).toBe(true);
  });
});

describe('withinBudget', () => {
  const never = () => new Promise(() => {});

  it('a step that hangs fails at the limit', async () => {
    await expect(withinBudget(never(), { at: 0 }, 60, 10)).rejects.toThrow('not measured in 0.06 s');
  });

  it('a slow page that keeps making progress (folds, a reload) does not: the limit is for a step', async () => {
    const budget = { at: 0 };
    const slow = (async () => {
      for (let i = 0; i < 5; i++) {
        await new Promise((r) => setTimeout(r, 30));
        budget.at = Date.now();
      }
      return 'done';
    })();
    await expect(withinBudget(slow, budget, 80, 10)).resolves.toBe('done');
  });
});
