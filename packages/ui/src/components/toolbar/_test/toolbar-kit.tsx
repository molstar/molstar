/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The toolbar tests' shared fixtures (`toolbar.test.tsx`, `toolbar-menu.test.tsx`): a mounted toolbar and its parts,
// the pointer and key events, the groups most cases use.

import { setImmediate } from 'node:timers/promises';
import { afterAll, afterEach, beforeAll, vi } from 'vitest';
import { DomProbe, flush, render, type ViewScope } from '../../../dom/index.js';
import { stubPointerCapture } from '../../../testing/gestures.js';
import { showPopovers } from '../../../testing/popovers.js';
import { Toolbar, type ToolbarGroup, type ToolbarMenuRow, type ToolbarProps } from '../toolbar.js';

/** The file's hooks: pointer capture stubbed, popovers shown, the body emptied and real timers after each test. */
export function toolbarFixtures() {
  let removePopoverStyle: (() => void) | undefined;
  afterAll(() => removePopoverStyle?.());
  beforeAll(() => {
    stubPointerCapture();
    removePopoverStyle = showPopovers();
  });
  afterEach(() => {
    document.body.innerHTML = '';
    vi.useRealTimers();
    DomProbe.on = undefined;
  });
}

export function mount(props: ToolbarProps, parent?: ViewScope) {
  const container = document.createElement('div');
  document.body.append(container);
  const dispose = render(() => <Toolbar {...props} />, container, parent);
  const buttons = () => [...container.querySelectorAll<HTMLButtonElement>('[data-toolbar-button]')];
  // by its title: its whole name, or the end of a name its caption starts (styles §10, a name holds the visible words)
  const button = (label: string) =>
    buttons().find((b) => {
      const name = b.getAttribute('aria-label') ?? '';
      return name === label || name.endsWith(`, ${label}`);
    })!;
  const menu = () => container.querySelector<HTMLElement>('[role="menu"]');
  const menus = () => [...container.querySelectorAll<HTMLElement>('[role="menu"]')];
  const rows = (m: Element | null = menu()) => [...(m?.children ?? [])].filter((r) => r.hasAttribute('data-menu-row'));
  return { container, dispose, buttons, button, menu, menus, rows };
}

export const key = (el: Element, k: string) =>
  el.dispatchEvent(new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true }));
export const over = (el: Element, from: Element | null = null) =>
  el.dispatchEvent(new PointerEvent('pointerover', { bubbles: true, pointerType: 'mouse', relatedTarget: from }));
export const out = (el: Element, to: Element | null = null) =>
  el.dispatchEvent(new PointerEvent('pointerout', { bubbles: true, pointerType: 'mouse', relatedTarget: to }));
/** The microtasks: a floating menu shows, then the focus goes into it. */
export const settle = async () => {
  await setImmediate(); // node's: fake timers never hold it
  flush();
};

export const levels: ToolbarMenuRow[] = [
  { id: 'atom', label: 'Atom', icon: 'pick-atom', group: 'level', choice: true },
  { id: 'residue', label: 'Residue', icon: 'pick-residue', group: 'level', choice: true },
];

export function groups(over: Partial<Record<string, unknown>> = {}): ToolbarGroup[] {
  return [
    {
      id: 'view',
      label: 'View',
      items: [
        { id: 'rotate', icon: 'rotate-3d', title: 'Rotate', run: vi.fn(), ...(over.rotate as object) },
        { id: 'select', icon: 'mouse-pointer-2', title: 'Select', menu: levels, ...(over.select as object) },
      ],
    },
    {
      id: 'camera',
      label: 'Camera',
      items: [
        { id: 'focus', icon: 'focus', title: 'Focus', run: vi.fn() },
        { id: 'expand', icon: 'maximize-2', title: 'Expand', run: vi.fn(), ...(over.expand as object) },
      ],
    },
  ];
}
