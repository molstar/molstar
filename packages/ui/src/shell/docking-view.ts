/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The main area in `over` (shell §2.1, Docking), the view's side: the main area fills the layout's box under the docked
// parts (its place in the docked tree an empty slot), its own layers follow the free rectangle (`--msui-shell-free-*`).

import { setStyle, watch } from '../dom/index.js';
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
  watch([shell.freeInsets], () => {
    const i = shell.freeInsets.value;
    setStyle(main, '--msui-shell-free-top', `${i.top}px`);
    setStyle(main, '--msui-shell-free-right', `${i.right}px`);
    setStyle(main, '--msui-shell-free-bottom', `${i.bottom}px`);
    setStyle(main, '--msui-shell-free-left', `${i.left}px`);
  });
}
