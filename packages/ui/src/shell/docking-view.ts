/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The main area in `over` (shell §2.1, Docking), the view's side: the main area fills the layout's box under the docked
// parts (its place in the docked tree an empty slot), its own layers follow the free rectangle (`--msui-shell-free-*`);
// a press on it focuses its content (`focusOnPress`).

import { on, setStyle, watch } from '../dom/index.js';
import { classes } from './_generated/shell.module.css.js';
import type { ShellModel } from './shell-model.js';

/** The main area's place in an `over` layout: the tree's leaf (an empty slot, the free rectangle) and the ground under it. */
export interface OverMain {
  /** In the docked tree where the main area would be: takes no pointer, what is under it takes it. */
  readonly slot: HTMLElement;
  /** Fills the layout's box under the parts and holds the main area. */
  readonly ground: HTMLElement;
}

/** The main area under the parts (`over`), or undefined in `beside` (the main area is the tree's leaf). */
export function overMain(shell: ShellModel, main: HTMLElement): OverMain | undefined {
  if (shell.docking !== 'over') return undefined;
  const doc = main.ownerDocument;
  const slot = doc.createElement('div');
  slot.className = classes.mainSlot;
  slot.setAttribute('data-msui-main-slot', '');
  const ground = doc.createElement('div');
  ground.className = classes.ground;
  ground.append(main);
  return { slot, ground };
}

/**
 * The free rectangle's insets on the main area (`over`): its own layers (the shared chrome, a page, a maximized window's
 * pane, the corner, the bottom handle) are laid out in the part no docked part covers; the windows over the parts.
 */
export function followFree(shell: ShellModel, main: HTMLElement): void {
  if (shell.docking !== 'over') return;
  // the docked parts' insets (the bands lie inside them, shell §2.1, Bands)
  watch([shell.bands.dockedInsets], () => {
    const i = shell.bands.dockedInsets.value;
    setStyle(main, '--msui-shell-free-top', `${i.top}px`);
    setStyle(main, '--msui-shell-free-right', `${i.right}px`);
    setStyle(main, '--msui-shell-free-bottom', `${i.bottom}px`);
    setStyle(main, '--msui-shell-free-left', `${i.left}px`);
  });
}

/** What takes a press itself (the browser focuses it, or it acts): a control, a link, an editable, a focusable box. */
const Takes = 'a[href], button, input, select, textarea, [contenteditable="true"], [tabindex]';
/** The content's focusable group (a stage's labelled canvas box, stage §2): where its keys are bound. */
const Group = '[role="group"][tabindex]:not([tabindex="-1"])';

/**
 * The press focuses the content (`ShellOptions.focusOnPress`, shell §2.1): a press in the app's content (`content`)
 * that nothing inside takes (the canvas, a box with nothing focusable) moves the focus to its focusable group (the
 * group around the press, else the content's first), without scrolling; a press on a control is the control's. In the
 * browser's order: at `pointerdown` (an app's canvas may prevent its default, and with it the browser's focus), then,
 * if the browser's own focus at `mousedown` lands on the main area (a press outside the group), back to the group. A
 * focus the content's own `pointerdown` handlers moved (anywhere) is theirs: left where they put it. The press ends at
 * its release anywhere (a touch's at its click: its compatibility `mousedown` comes after `pointerup`) or its cancel.
 */
export function focusOnPress(shell: ShellModel, main: HTMLElement, content: HTMLElement): void {
  if (!shell.focusOnPress) return;
  let pressed: HTMLElement | undefined;
  // a touch (or a pen) sends the compatibility mousedown after its pointerup: its press ends at its click
  let touch = false;
  // the focus as the press began (before the content's own handlers): one they moved is theirs, kept
  let before: Element | null = null;
  const began = () => {
    before = main.ownerDocument.activeElement;
  };
  on(main, 'pointerdown', began, { capture: true });
  on<PointerEvent>(main, 'pointerdown', (e) => {
    pressed = undefined;
    const t = e.target;
    if (e.button !== 0 || !(t instanceof Element) || !content.contains(t)) return;
    if (main.ownerDocument.activeElement !== before) return;
    const near = t.closest(Takes);
    const taker = near && content.contains(near) ? near : null;
    if (taker && !taker.matches(Group)) return;
    const group = taker ?? content.querySelector(Group);
    if (!(group instanceof HTMLElement)) return;
    pressed = group;
    touch = e.pointerType !== 'mouse';
    const active = group.ownerDocument.activeElement;
    if (!active || !group.contains(active)) group.focus({ preventScroll: true });
  });
  on<FocusEvent>(main, 'focusin', (e) => {
    if (pressed && e.target === main) pressed.focus({ preventScroll: true });
  });
  const done = () => {
    pressed = undefined;
  };
  // the press ends wherever it is released (outside the main area too): nothing left to redirect a later focus
  const doc = main.ownerDocument;
  on(doc, 'pointerup', () => touch || done(), { capture: true });
  on(doc, 'pointercancel', done, { capture: true });
  on(doc, 'click', done);
}
