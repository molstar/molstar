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

const init = { bubbles: true, cancelable: true, composed: true, button: 0 };

/** The compatibility mousedown and its default: the focus to the nearest focusable ancestor, unless prevented. */
function mousedown(target: Element) {
  const md = new MouseEvent('mousedown', init);
  target.dispatchEvent(md);
  if (!md.defaultPrevented) {
    target
      .closest<HTMLElement>('a[href], button, input, select, textarea, [contenteditable="true"], [tabindex]')
      ?.focus();
  }
}

/**
 * A press in the browser's order; `prevent` is the app's pointerdown handler preventing its default (a canvas's). A
 * mouse sends the compatibility mousedown before pointerup; a touch after it (pointerdown, pointerup, mousedown,
 * mouseup, click).
 */
function press(target: Element, prevent = false, pointerType: 'mouse' | 'touch' = 'mouse') {
  const stop = (e: Event) => e.preventDefault();
  if (prevent) target.addEventListener('pointerdown', stop);
  const down = new PointerEvent('pointerdown', { ...init, pointerType });
  target.dispatchEvent(down);
  // a prevented pointerdown sends no compatibility mouse events (and so no focus by the browser)
  if (!down.defaultPrevented && pointerType === 'mouse') mousedown(target);
  target.dispatchEvent(new PointerEvent('pointerup', { ...init, pointerType }));
  if (!down.defaultPrevented && pointerType === 'touch') mousedown(target);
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

  it('a focus the content’s own pointerdown set stays where it put it', () => {
    const m = mount({ docking: 'over' });
    const input = m.q<HTMLInputElement>('[data-input="files"]')!;
    const canvas = m.q('[data-canvas]')!;
    const focusInput = () => input.focus();
    canvas.addEventListener('pointerdown', focusInput);
    press(canvas, true);
    canvas.removeEventListener('pointerdown', focusInput);
    expect(active()).toBe(input);
  });

  it('a press released outside the main area leaves nothing behind: a later focus of the main area stays there', () => {
    const m = mount({ docking: 'over' });
    const blank = m.q('[data-blank]')!;
    blank.dispatchEvent(new PointerEvent('pointerdown', { ...init, pointerType: 'mouse' }));
    document.body.dispatchEvent(new PointerEvent('pointerup', { ...init, pointerType: 'mouse' }));
    flush();
    m.main().focus();
    expect(active()).toBe(m.main());
  });

  it('a tap (touch: the compatibility mousedown after pointerup) on a blank box ends on the group', () => {
    const m = mount({ docking: 'over' });
    press(m.q('[data-blank]')!, false, 'touch');
    expect(active()).toBe(m.q('[data-box]'));
    // and the tap's press is over: a later focus of the main area stays there
    m.main().focus();
    expect(active()).toBe(m.main());
  });
});
