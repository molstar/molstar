/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { ActionBar, type ActionBarProps } from '../action-bar.js';

// jsdom lays nothing out: a button is 60 wide with its words, 20 without, the bar as wide as `room`
let room = 1000;
const wide = (el: Element) => {
  if (!el.matches('[role="toolbar"]')) return 0;
  const compact = el.hasAttribute('data-compact');
  return [...el.children]
    .filter((b) => !(b as HTMLElement).hidden)
    .reduce((n, b) => n + (b.matches('[data-icon-only]') || (compact && b.matches('[data-has-icon]')) ? 20 : 60), 0);
};
let dispose: (() => void) | undefined;
beforeEach(() => {
  vi.spyOn(HTMLElement.prototype, 'scrollWidth', 'get').mockImplementation(function (this: HTMLElement) {
    return wide(this);
  });
  vi.spyOn(HTMLElement.prototype, 'clientWidth', 'get').mockImplementation(() => room);
});
afterEach(() => {
  dispose?.();
  dispose = undefined;
  room = 1000;
  document.body.innerHTML = '';
  vi.restoreAllMocks();
});

const run = vi.fn();
const act = (id: string, icon?: 'eye') => ({ id, label: id, run: () => run(id), ...(icon ? { icon } : {}) });
const five = ['a', 'b', 'c', 'd', 'e'].map((id) => act(id, 'eye'));

async function mount(props: Partial<ActionBarProps> = {}) {
  const el = document.createElement('div');
  el.className = 'msui-root';
  document.body.append(el);
  dispose = render(() => <ActionBar label="Actions" actions={five} {...props} />, el);
  const settle = async () => {
    flush();
    await Promise.resolve();
    await Promise.resolve();
  };
  await settle();
  const bar = () => el.querySelector('[role="toolbar"]')!;
  const more = () => bar().querySelector<HTMLElement>('[data-action="more"]')!;
  return {
    settle,
    bar,
    more,
    buttons: () =>
      [...bar().children]
        .filter((b) => !(b as HTMLElement).hidden)
        .map((b) => b.getAttribute('data-action') + (bar().hasAttribute('data-compact') ? '' : '+')),
    menu: () => {
      more().click();
      flush();
      const rows = [...document.querySelectorAll('[role^="menuitem"]')].map((r) => r.textContent);
      document
        .querySelector('[role="menu"]')!
        .dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
      flush();
      return rows;
    },
  };
}

describe('an action bar (styles §8.5)', () => {
  it('shows at most `max` with their words, the rest in "…", then what is only ever there', async () => {
    const t = await mount({ more: () => [act('z')] });
    expect(t.buttons()).toEqual(['a+', 'b+', 'c+', 'more+']);
    expect(t.menu()).toEqual(['d', 'e', 'z']);
    t.bar().querySelector<HTMLElement>('[data-action="b"]')!.click();
    expect(run).toHaveBeenLastCalledWith('b');
  });

  it('has no "…" with nothing for it', async () => {
    const t = await mount({ actions: five.slice(0, 2) });
    expect(t.buttons()).toEqual(['a+', 'b+']);
  });

  it('short of room drops the words, then the last actions into "…"', async () => {
    room = 90;
    const t = await mount({ actions: five.slice(0, 3) });
    expect(t.buttons()).toEqual(['a', 'b', 'c']);
    expect(t.bar().querySelector('[data-action="a"]')!.getAttribute('aria-label')).toBe('a');
    dispose!();
    room = 45;
    const less = await mount({ actions: five.slice(0, 3) });
    expect(less.buttons()).toEqual(['a', 'more']);
    expect(less.menu()).toEqual(['b', 'c']);
  });

  it('shows a short word, the whole name its tip, its accessible name and its row in "…" (action §1)', async () => {
    const add = { ...act('Add representation', 'eye'), short: 'Add' };
    const t = await mount({ actions: [add, act('b'), add], max: 2 });
    const b = t.bar().querySelector('[data-action="Add representation"]')!;
    expect(b.textContent).toBe('Add');
    expect(b.getAttribute('aria-label')).toBe('Add representation');
    expect(b.getAttribute('data-tip')).toBe('Add representation');
    expect(t.menu()).toEqual(['Add representation']);
  });

  it('follows its actions: one that comes or goes, another list', async () => {
    const actions = new State<readonly ReturnType<typeof act>[]>(five.slice(0, 2));
    const t = await mount({ actions });
    actions.set(five.slice(1));
    await t.settle();
    expect(t.buttons()).toEqual(['b+', 'c+', 'd+', 'more+']);
  });

  it('one with `items` opens them, and is a submenu in "…"', async () => {
    const kinds = { ...act('Add', 'eye'), items: () => [act('Cartoon'), act('Surface')] };
    const t = await mount({ actions: [kinds] });
    const add = t.bar().querySelector<HTMLElement>('[data-action="Add"]')!;
    expect(add.getAttribute('aria-haspopup')).toBe('menu');
    add.click();
    flush();
    expect([...document.querySelectorAll('[role^="menuitem"]')].map((r) => r.textContent)).toEqual([
      'Cartoon',
      'Surface',
    ]);
  });
});
