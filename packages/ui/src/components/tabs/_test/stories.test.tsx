// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { flush } from '../../../dom/index.js';
import { axeViolations } from '../../../testing/axe.js';
import * as Stories from '../_stories/tabs.stories.js';

// The stories are the contract (tabs §1): each draws its strips, axe clean.

afterEach(() => {
  document.body.innerHTML = '';
});

const draw = async (name: 'Worded' | 'IconOnly' | 'Overflow') => {
  const el = (Stories[name] as { render: () => HTMLElement }).render();
  document.body.append(el);
  await Promise.resolve();
  flush();
  return el;
};

describe('Tabs stories', () => {
  it('Worded: a strip in each theme, the disabled tab’s reason in its tip, axe clean', async () => {
    const el = await draw('Worded');
    const lists = el.querySelectorAll('[role=tablist]');
    expect(lists).toHaveLength(2);
    expect(el.querySelector('[role=tab][aria-disabled=true]')?.getAttribute('data-tip')).toBe('Nothing to export yet');
    expect(el.querySelectorAll('[role=tabpanel]')).toHaveLength(2);
    expect(await axeViolations(el)).toBe('');
  });

  it('Icon only: every tab named by its label, axe clean', async () => {
    const el = await draw('IconOnly');
    const tabs = [...el.querySelectorAll('[role=tab]')].slice(0, 4);
    expect(tabs.map((t) => t.getAttribute('aria-label'))).toEqual(['Shapes', 'Surfaces', 'Lines', 'Points']);
    expect(await axeViolations(el)).toBe('');
  });

  it('Overflow: eight tabs, two hidden, a menu strip and a select strip, axe clean', async () => {
    const el = await draw('Overflow');
    const lists = [...el.querySelectorAll('[role=tablist]')];
    expect(lists.map((l) => l.getAttribute('aria-label'))).toEqual(['Settings (menu)', 'Settings (select)']);
    expect(lists[0].querySelectorAll('[role=tab]')).toHaveLength(8);
    expect(lists[0].querySelectorAll('[role=tab][hidden]')).toHaveLength(2);
    // a hidden tab shown by its switch
    const show = el.querySelector<HTMLInputElement>('input[type=checkbox]')!;
    show.click();
    flush();
    expect(lists[0].querySelectorAll('[role=tab][hidden]')).toHaveLength(1);
    expect(await axeViolations(el)).toBe('');
  });
});
