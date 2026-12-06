/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Placements story on the built parts (shell §2.1, Placements), driven through its controls as a person does: the
// toolbar's items (a press, ↓ to open the menu, Enter on a row) and Escape through the shell's keys. Each case of the
// design mock's twin, on the shell: beside on each side and the press's toggle; replace, over, one over at a time and
// Escape; a refusal greyed and changing nothing; the motion.

import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { flush, render } from '../../dom/index.js';
import { showPopovers } from '../../testing/popovers.js';
import { stubPointerCapture } from '../../testing/gestures.js';
import type { ShellModel } from '../shell-model.js';
import { PlacementsDemo } from '../_stories/placements.js';
import { key, microtasks } from './fixture.js';

let removePopovers: (() => void) | undefined;
beforeAll(() => {
  stubPointerCapture();
  removePopovers = showPopovers();
});
afterAll(() => removePopovers?.());

let reduced = false;
let cleanup: (() => void) | undefined;
beforeEach(() => {
  reduced = false;
  vi.stubGlobal('matchMedia', (q: string) => ({
    matches: reduced && q.includes('reduce'),
    addEventListener() {},
    removeEventListener() {},
  }));
});
afterEach(() => {
  const menu = document.querySelector('[role="menu"]');
  if (menu) key(menu, 'Escape');
  cleanup?.();
  cleanup = undefined;
});

/** The story's shell, its main area 760 × 380 (Files at the left, 180 px: the free rectangle 580 × 380 from x 180). */
function mount() {
  let shell!: ShellModel;
  const container = document.createElement('div');
  container.className = 'msui-root';
  document.body.append(container);
  const dispose = render(
    () => (
      <PlacementsDemo
        setup={(s) => {
          shell = s;
          s.setArea(760, 380);
        }}
      />
    ),
    container,
  );
  flush();
  cleanup = () => {
    dispose();
    container.remove();
  };
  const q = <T extends Element = HTMLElement>(s: string) => container.querySelector<T>(s);
  return { shell, root: container, q };
}

type Story = ReturnType<typeof mount>;

const item = (m: Story, title: string) => m.q<HTMLButtonElement>(`[data-toolbar-button][aria-label="${title}"]`)!;
const readout = (m: Story, name: string) => m.q(`[data-readout="${name}"]`)!.textContent;

/** Enter on a focused button, as the browser does it: the keydown, then (not prevented) its click (`detail` 0). */
function enter(el: HTMLElement) {
  el.focus();
  if (!key(el, 'Enter').defaultPrevented) el.click();
  flush();
}

/** The toolbar item's press: Enter on it. */
function pressItem(m: Story, title: string) {
  enter(item(m, title));
}

/** ↓ on the item opens its menu; Enter on the row picks it. */
function choose(m: Story, title: string, row: string) {
  const button = item(m, title);
  button.focus();
  key(button, 'ArrowDown');
  enter(rowOf(row));
}

function rowOf(label: string): HTMLElement {
  return [...document.querySelectorAll<HTMLElement>('[role="menu"] [data-menu-row]')].find(
    (r) => r.textContent?.trim() === label,
  )!;
}

const groupSize = (m: Story, ref: string) => {
  const node = m.shell.paneNode(ref)!;
  return m.q(`[data-node="${node}"]`)!.style.getPropertyValue('--msui-shell-size');
};

describe('the Placements story', () => {
  it('beside on each side takes 40 % of the free rectangle; the press toggles it', async () => {
    const m = mount();
    pressItem(m, 'Place Chart');
    expect(readout(m, 'chart')).toBe('chart beside right');
    expect(groupSize(m, 'chart')).toBe('232px');
    expect(readout(m, 'motion')).toBe('motion cut');
    choose(m, 'Place Chart', 'Beside the content, left');
    expect(readout(m, 'chart')).toBe('chart beside left');
    expect(readout(m, 'motion')).toBe('motion slide');
    choose(m, 'Place Chart', 'Beside the content, bottom');
    expect(groupSize(m, 'chart')).toBe('152px');
    choose(m, 'Place Chart', 'Beside the content, top');
    expect(readout(m, 'content')).toBe('content 180,152 580×228');
    pressItem(m, 'Place Chart');
    expect(readout(m, 'chart')).toBe('chart off');
    const frame = m.q('[data-msui-view="chart"]');
    expect(!frame || !!frame.closest('[hidden], [data-shown="false"]')).toBe(true);
    await microtasks();
  });

  it('the item’s menu opens with the focus on the placement it has (its checked row), from ↓', async () => {
    const m = mount();
    choose(m, 'Place Chart', 'Beside the content, left');
    expect(readout(m, 'chart')).toBe('chart beside left');
    const button = item(m, 'Place Chart');
    button.focus();
    key(button, 'ArrowDown');
    await microtasks();
    flush();
    const focused = document.activeElement as HTMLElement;
    expect(focused.textContent?.trim()).toBe('Beside the content, left');
    expect(focused.getAttribute('role')).toBe('menuitemradio');
    expect(focused.getAttribute('aria-checked')).toBe('true');
  });

  it('replace takes the content away; over dims it; a second over ends the first; Escape removes over', () => {
    const m = mount();
    choose(m, 'Place Chart', 'Replace the content');
    expect(m.shell.maximized.value).toBe('chart');
    expect(m.q('[data-msui-content-ground]')!.hidden).toBe(true);
    choose(m, 'Place Chart', 'Over the content');
    expect(readout(m, 'motion')).toBe('motion fade');
    expect(m.q('[data-over-view="chart"]')).not.toBeNull();
    expect(m.q('[data-scene]')!.parentElement!.hasAttribute('data-dimmed')).toBe(true);
    choose(m, 'Place Properties', 'Over the content');
    expect(readout(m, 'chart')).toBe('chart off');
    expect(readout(m, 'properties')).toBe('properties over');
    key(m.q('[data-over-view] [role="group"], [data-over-view] button')!, 'Escape');
    expect(readout(m, 'properties')).toBe('properties off');
    expect(m.q('[data-scene]')!.parentElement!.hasAttribute('data-dimmed')).toBe(false);
    expect(document.activeElement).toBe(m.q('[data-scene]'));
  });

  it('a refused placement greys its row with its reason and changes nothing', () => {
    const m = mount();
    const button = item(m, 'Place Properties');
    button.focus();
    key(button, 'ArrowDown');
    const row = rowOf('Beside the content, right');
    expect(row.getAttribute('aria-disabled')).toBe('true');
    expect(row.getAttribute('aria-description')).toContain('Properties is too wide to sit beside the content');
    enter(row);
    expect(readout(m, 'properties')).toBe('properties off');
    expect(m.shell.place('properties', 'beside', 'right')).toEqual({
      ok: false,
      reason: 'Properties is too wide to sit beside the content',
    });
  });

  it('the motion: a cut to or from off, a fade into or out of over, a slide between beside and replace; reduced, a fade', async () => {
    reduced = true;
    const m = mount();
    pressItem(m, 'Place Chart');
    choose(m, 'Place Chart', 'Replace the content');
    expect(readout(m, 'motion')).toBe('motion slide');
    await microtasks();
    expect(m.q(`[data-pane="${m.shell.paneNode('chart')}"]`)!.getAttribute('data-placement-motion')).toBe('fade');
  });
});
