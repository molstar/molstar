/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The press focuses the content (shell §2.1, `focusOnPress`): a press in the app's content that nothing inside takes
// moves the focus to its focusable group, without scrolling; on in `over`, off in `beside`. Driven in the browser's
// event order: pointerdown, mousedown and its default (the focus to the nearest focusable ancestor, unless the
// pointerdown or the mousedown was prevented), pointerup, mouseup, click. jsdom runs no default: `press` does it.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { flush } from '../../dom/index.js';
import type { ShellOptions } from '../shell-model.js';
import { type Mounted, mountShell, probeView } from './fixture.js';

let m: Mounted | undefined;
beforeEach(() => {
  vi.stubGlobal('matchMedia', () => ({ matches: false, addEventListener() {}, removeEventListener() {} }));
});
afterEach(() => {
  m?.dispose();
  m = undefined;
});

/** The app's content: a labelled canvas box (a focusable group) holding a canvas, a blank box beside it, a button. */
function mount(options: ShellOptions = {}) {
  m = mountShell([probeView('files', { home: 'left' }), probeView('properties')], options, {
    main: () => (
      <div data-app-main="" style="display: flex;">
        <div role="group" tabIndex={0} aria-label="Scene" data-box="">
          <canvas data-canvas="" />
        </div>
        <div data-blank="">nothing focusable</div>
        <button type="button" data-act="">
          Act
        </button>
      </div>
    ),
  });
  m.shell.show('properties');
  flush();
  return m;
}

/** A press in the browser's order; `prevent` is the app's pointerdown handler preventing its default (a canvas's). */
function press(target: Element, prevent = false) {
  const stop = (e: Event) => e.preventDefault();
  if (prevent) target.addEventListener('pointerdown', stop);
  const init = { bubbles: true, cancelable: true, composed: true, button: 0 };
  const down = new PointerEvent('pointerdown', init);
  target.dispatchEvent(down);
  // a prevented pointerdown sends no compatibility mouse events (and so no focus by the browser)
  if (!down.defaultPrevented) {
    const md = new MouseEvent('mousedown', init);
    target.dispatchEvent(md);
    if (!md.defaultPrevented) {
      const focusable = target.closest<HTMLElement>(
        'a[href], button, input, select, textarea, [contenteditable="true"], [tabindex]',
      );
      focusable?.focus();
    }
  }
  target.dispatchEvent(new PointerEvent('pointerup', init));
  if (!down.defaultPrevented) target.dispatchEvent(new MouseEvent('mouseup', init));
  target.dispatchEvent(new MouseEvent('click', init));
  if (prevent) target.removeEventListener('pointerdown', stop);
  flush();
}

const active = () => document.activeElement;

describe('focusOnPress', () => {
  it('over: a press on the canvas whose app prevents its default focuses the group, without scrolling', () => {
    const m = mount({ docking: 'over' });
    expect(m.shell.focusOnPress).toBe(true);
    const box = m.q('[data-box]')!;
    const focus = vi.spyOn(box, 'focus');
    press(m.q('[data-canvas]')!, true);
    expect(active()).toBe(box);
    expect(focus).toHaveBeenCalledWith({ preventScroll: true });
  });

  it('over: a press on a blank box of the content (the browser focuses the main area) ends on the group', () => {
    const m = mount({ docking: 'over' });
    press(m.q('[data-blank]')!);
    expect(active()).toBe(m.q('[data-box]'));
  });

  it('a press on a control is the control’s', () => {
    const m = mount({ docking: 'over' });
    press(m.q('[data-act]')!);
    expect(active()).toBe(m.q('[data-act]'));
  });

  it('a press in a docked view is the view’s: the focus does not jump to the content', () => {
    const m = mount({ docking: 'over' });
    const input = m.q<HTMLInputElement>('[data-input="files"]')!;
    input.focus();
    press(m.q('[data-probe="files"]')!);
    expect(active()).toBe(input);
  });

  it('beside: off by default (the press leaves the focus where the browser put it); on by the option', () => {
    const m = mount();
    expect(m.shell.focusOnPress).toBe(false);
    press(m.q('[data-canvas]')!, true);
    expect(active()).not.toBe(m.q('[data-box]'));
    m.dispose();
    const on = mount({ focusOnPress: true });
    press(on.q('[data-canvas]')!, true);
    expect(active()).toBe(on.q('[data-box]'));
  });

  it('a press while the group already holds the focus leaves it there', () => {
    const m = mount({ docking: 'over' });
    const box = m.q('[data-box]')!;
    box.focus();
    const focus = vi.spyOn(box, 'focus');
    press(m.q('[data-canvas]')!, true);
    expect(active()).toBe(box);
    expect(focus).not.toHaveBeenCalled();
  });
});
