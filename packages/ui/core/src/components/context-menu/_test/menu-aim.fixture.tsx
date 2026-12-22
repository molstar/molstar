/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page `menu-aim.browser.ts` builds and loads in Chromium (by hand, `test:browser`): a stage's folded toolbar in
// the window's bottom right corner (its menu opens above its button, its submenus beside it on the side with room,
// moved up to stay in the window) and
// a context menu opened at a point, both on the one menu level (context-menu §2). `window.menus` reads the page: the
// open flyouts, a row's box, the row under the pointer, and a trace of every pointer move (the flyouts open at it).

import '../../../styles/base.js';
import { render } from '../../../dom/index.js';
import { StageToolbar } from '../../../stage/toolbar.js';
import { state } from '../../../state.js';
import { adoptStyles } from '../../../styles/registry.js';
import type { ToolbarGroup, ToolbarMenuRow } from '../../toolbar/toolbar.js';
import { type ContextMenuItem, openContextMenu } from '../context-menu.js';

const ran = state('');
const sub = (id: string): ToolbarMenuRow[] =>
  ['Front', 'Top', 'Side', 'Fit all', 'Fit selection', 'Fit the focus'].map((label) => ({
    id: `${id}:${label}`,
    label,
    run: () => ran.set(`${id} ${label}`),
  }));
const groups: ToolbarGroup[] = [
  {
    id: 'camera',
    label: 'Camera',
    // Reset under Expand: its flyout, moved up to stay in the window, reaches above its row, so a diagonal into it
    // crosses Expand (the four corners of the aim's area)
    items: [
      { id: 'spin', icon: 'rotate-3d', title: 'Spin', pressed: state(false), run: () => ran.set('spin') },
      { id: 'expand', icon: 'maximize-2', title: 'Expand the viewport', run: () => ran.set('expand') },
      { id: 'reset', icon: 'rotate-ccw', title: 'Reset the camera', run: () => ran.set('reset'), menu: sub('reset') },
      { id: 'orient', icon: 'crosshair', title: 'Orient', run: () => ran.set('orient'), menu: sub('orient') },
    ],
  },
];

adoptStyles(document);
const container = document.createElement('div');
container.className = 'msui-root';
container.style.cssText = 'position: fixed; inset: 0;';
document.body.append(container);
render(
  () => (
    <div
      data-msui-stage=""
      id="stage"
      style="position: absolute; right: 0; bottom: 0; width: 400px; height: 560px; display: flex; align-items: flex-end; justify-content: flex-end; padding: 8px;"
    >
      <StageToolbar groups={groups} collapsed />
    </div>
  ),
  container,
);

const contextItems = (): ContextMenuItem[] => {
  const colors = ['By strand', 'By kind', 'By bead', 'By Weight', 'By confidence', 'Uniform'].map((label) => ({
    id: label,
    label,
    run: () => ran.set(label),
  }));
  return [
    { id: 'color', label: 'Color', items: colors, run: () => {} },
    { id: 'hide', label: 'Hide', run: () => ran.set('hide') },
    { id: 'isolate', label: 'Isolate', run: () => ran.set('isolate') },
    { id: 'more', label: 'More', items: colors.map((c) => ({ ...c, id: `more:${c.id}` })), run: () => {} },
  ];
};

const frame = () => new Promise<number>((done) => requestAnimationFrame(done));
const rows = () => [...document.querySelectorAll<HTMLElement>('[data-menu-row]')];
const rowOf = (label: string) => rows().find((r) => r.textContent?.trim() === label);
const flyouts = () => [...document.querySelectorAll<HTMLElement>('[role="menu"][id^="msui-cm-sub"]')];
/** A flyout's accessible name: the row it opened from (`aria-labelledby`). */
const nameOf = (f: HTMLElement) =>
  document.getElementById(f.getAttribute('aria-labelledby') ?? '')?.textContent?.trim() ?? '';
/** The open flyouts' names. */
const openFlyouts = () => flyouts().map(nameOf);

/** Each pointer move while tracing: where it was, the row under it, the flyouts open after it was handled. */
interface Step {
  readonly x: number;
  readonly y: number;
  readonly t: number;
  readonly over: string | undefined;
  readonly flyouts: readonly string[];
}
let trace: Step[] | undefined;
window.addEventListener('pointermove', (e) => {
  if (!trace) return;
  const over = (e.target as Element).closest?.('[data-menu-row]')?.textContent?.trim();
  trace.push({ x: e.clientX, y: e.clientY, t: performance.now(), over, flyouts: openFlyouts() });
});

let closeContext: (() => void) | undefined;

declare global {
  interface Window {
    menus: typeof menus;
  }
}

const menus = {
  frame,
  async ready(): Promise<boolean> {
    for (let i = 0; i < 100 && !document.querySelector('[data-msui-stage-toolbar] [data-toolbar-button]'); i++)
      await frame();
    return !!document.querySelector('[data-msui-stage-toolbar] [data-toolbar-button]');
  },
  /** The folded toolbar's one button's box. */
  button(): DOMRect {
    return document.querySelector('[data-msui-stage-toolbar] [data-toolbar-button]')!.getBoundingClientRect();
  },
  /** A row's box, by its label (`undefined`: none open). */
  row(label: string): DOMRect | undefined {
    return rowOf(label)?.getBoundingClientRect();
  },
  /** The open flyouts' boxes and the side each took. */
  flyouts(): { label: string; side: string | undefined; box: DOMRect }[] {
    return flyouts().map((f) => ({
      label: nameOf(f),
      side: f.dataset.side,
      box: f.getBoundingClientRect(),
    }));
  },
  /** The row the pointer is over now (`:hover`), by its label. */
  hovered(): string | undefined {
    const over = rows().filter((r) => r.matches(':hover'));
    return over[over.length - 1]?.textContent?.trim();
  },
  /** Starts recording the pointer's moves. */
  track(): void {
    trace = [];
  },
  /** The moves recorded since `track`, and stops recording. */
  trace(): Step[] {
    const t = trace ?? [];
    trace = undefined;
    return t;
  },
  /** A context menu at a point (its flyouts on a rest of 300 ms). */
  openContext(x: number, y: number): void {
    closeContext?.();
    closeContext = openContextMenu(container, { x, y }, contextItems(), undefined, { pointer: true });
  },
  /** A context menu of a short row and one of a long value: its box, each row's, its label's and its value's. */
  openLong(): { menu: DOMRect; rows: { row: DOMRect; label: DOMRect; hint: DOMRect }[] } {
    closeContext?.();
    const value = 'The value is a sentence of its own, longer than a menu may be wide, so it goes on to another line';
    const items: ContextMenuItem[] = [
      { id: 'short', label: 'Opacity', hint: '50 %', run: () => {} },
      { id: 'long', label: 'Color by confidence', hint: value, run: () => {} },
    ];
    closeContext = openContextMenu(container, { x: 20, y: 20 }, items, undefined, { pointer: true });
    const menu = document.querySelector<HTMLElement>('[role="menu"]')!;
    for (const a of menu.getAnimations()) a.finish();
    return {
      menu: menu.getBoundingClientRect(),
      rows: [...menu.querySelectorAll<HTMLElement>('[data-menu-row]')].map((row) => ({
        row: row.getBoundingClientRect(),
        label: row.children[0].getBoundingClientRect(),
        hint: row.children[1].getBoundingClientRect(),
      })),
    };
  },
  /** Every menu closed (Escape until none is open). */
  async closeAll(): Promise<void> {
    closeContext?.();
    closeContext = undefined;
    for (let i = 0; i < 4 && document.querySelector('[role="menu"]'); i++) {
      document.body.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true }));
      await frame();
    }
  },
  menuOpen(): boolean {
    return !!document.querySelector('[role="menu"]');
  },
};
window.menus = menus;
