/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { paneMenu } from '../view-menu.js';
import { flush, render } from '../../dom/index.js';
import { PaneLabel } from '../pane-label.js';
import { ShellModel, type ShellViewDef } from '../shell-model.js';
import { standardParts } from '../standard-parts.js';

// A pane's label (shell §2.1, The pane's label): its title, its menu, its double click. Its look beside the line is
// `pane-label.browser.ts`'s.

const view = (id: string): ShellViewDef => ({
  id,
  title: id[0].toUpperCase() + id.slice(1),
  icon: 'box',
  canvas: true,
  home: 'stage',
  render: { mount: () => () => {} },
});

let disposers: (() => void)[] = [];
afterEach(() => {
  for (const d of disposers) d();
  disposers = [];
  document.body.innerHTML = '';
});

function mount(pane = 'left') {
  const shell = new ShellModel({ parts: standardParts(), moves: 'all' });
  shell.setArea(1000, 600);
  shell.registerViews([view('left'), view('right')]);
  shell.place('left', 'beside', 'right');
  shell.place('right', 'beside', 'bottom');
  const box = document.createElement('div');
  box.className = 'msui-root';
  document.body.append(box);
  let picked = '';
  disposers.push(
    render(
      () => (
        <PaneLabel
          shell={shell}
          pane={pane}
          icon="eye"
          rows={() => [{ id: 'side', label: 'Side', run: () => (picked = 'side') }]}
          menu={() => paneMenu(shell, pane)}
        />
      ),
      box,
    ),
  );
  flush();
  const block = box.querySelector<HTMLElement>('[data-stage-block]')!;
  const button = block.querySelector('button')!;
  const rows = () => [...document.querySelectorAll('[role^="menuitem"]')].map((r) => r.textContent?.trim());
  return { shell, block, button, rows, picked: () => picked };
}

const dblclick = (el: Element) => el.dispatchEvent(new MouseEvent('dblclick', { bubbles: true }));

describe('PaneLabel', () => {
  it('says what the pane shows, a group named by it; its button opens a menu', () => {
    const { block, button } = mount();
    expect(block.textContent).toBe('Left');
    expect(block.getAttribute('aria-label')).toBe('Left');
    expect([button.getAttribute('aria-haspopup'), button.getAttribute('aria-label')]).toEqual(['menu', 'Pane options']);
  });

  it('its menu: the app’s rows first, then the pane’s, Maximize first of them', () => {
    const { button, rows, picked } = mount();
    button.click();
    flush();
    expect(button.getAttribute('aria-expanded')).toBe('true');
    const all = rows();
    expect(all.slice(0, 2)).toEqual(['Side', 'Maximize']);
    expect(all).toContain('Close');
    (document.querySelector('[role^="menuitem"]') as HTMLElement).click();
    flush();
    expect(picked()).toBe('side');
    expect(button.hasAttribute('aria-expanded')).toBe(false);
  });

  it('its button out of sight at a click, no menu; the next click opens one', () => {
    const { button, rows } = mount();
    let top = -50;
    button.getBoundingClientRect = () =>
      ({ left: 0, top, right: 20, bottom: top + 20, width: 20, height: 20 }) as DOMRect;
    button.click();
    flush();
    expect(rows()).toEqual([]);
    top = 50;
    button.click();
    flush();
    expect(rows().length).toBeGreaterThan(0);
    button.click();
    flush();
    expect(rows()).toEqual([]);
  });

  it('a double click beside its button fills the area with the pane, and a second brings every pane back', () => {
    const { shell, block, button } = mount();
    dblclick(block.lastElementChild!);
    expect(shell.maximized.value).toBe('left');
    expect(block.getAttribute('data-tip')).toBe('Show every pane');
    dblclick(block);
    expect(shell.maximized.value).toBe(undefined);
    // on the button, a double click is the menu's two clicks
    dblclick(button);
    expect(shell.maximized.value).toBe(undefined);
  });

  it('the content’s label: its Maximize is the label’s', () => {
    const { shell, button, rows, block } = mount('content');
    button.click();
    flush();
    expect(rows()).toEqual(['Side', 'Maximize']);
    dblclick(block);
    expect(shell.maximized.value).toBe('content');
  });
});
