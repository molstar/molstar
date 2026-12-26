/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The root of what a page mounts in an element of its own (viewer › Hosts › Panels alone, Look, Keys, Dispose): its
// styles, its theme or the page's, its keys, the focus it gives back. A panel's, the line's, a control's.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { type Child, render } from '@molstar/ui/dom';
import { themeForColor } from '@molstar/ui/stage/canvas-ink';
import { defineStyles } from '@molstar/ui/styles/registry';
import { ThemeAttribute, type ThemeName } from '@molstar/ui/styles/theme';
import type { StructPlugin } from '@molstar/struct-plugin';
import { ownKeys } from '../own-keys.js';
import { followBehind } from '../page-background.js';
import { ViewerRoot } from '../root.js';
import { viewerStylesElement } from '../theme.js';

const R = `[${ViewerRoot}][data-struct-panel]`;
/** How tall a panel that scrolls its own parts is where its element does not say. */
const PanelHeight = '420px';
/** The class of the view of one that scrolls its own parts: it has the room over the line. */
export const PanelFill = 'struct-panel-fill';
defineStyles(
  'struct-viewer/panel',
  `@layer msui.components {
  /* alone in a plain block, that is a column: so an element with only a max-height bounds the panel too (a percentage
     of that is none). Any display of the page's wins. */
  :where(div, section, aside, article, main):where(:has(> ${R}:only-child):not([hidden])) {
    display: flex;
    flex-direction: column;
  }
  /* the page's surface shows: as wide as its element, as tall as what is in it, or the element's height */
  ${R} {
    flex-direction: column;
    /* over a page's own rule for every element, which no layer wins over: as wide as its element, the padding in it */
    box-sizing: border-box !important;
    height: auto;
    min-height: 0;
    max-height: 100%;
    /* a surface's side padding, so its text starts at --msui-inset (ui styles §5) */
    padding-inline: var(--msui-surface-pad);
    background: none;
  }
  /* one that scrolls its own parts: the element's height or max-height, else one of ours; one that says it fits
     (Scene's rows alone, its inspector alone) is as tall as what is in it, up to that */
  ${R}[data-panel-fill]:not(:has([data-panel-fit])) {
    flex: 1 1 ${PanelHeight};
    height: ${PanelHeight};
  }
  ${R}[data-panel-fill]:has([data-panel-fit]) {
    flex: 1 1 auto;
  }
  ${R} > .${PanelFill} {
    display: flex;
    flex: 1 1 auto;
    flex-direction: column;
    min-height: 0;
  }
  /* with no theme given, the surfaces are mixed from the color the page paints behind it */
  ${R}[data-panel-behind] {
    --msui-bg: var(--panel-behind);
  }
  /* a finger's: what is pressed 40px high, and a field's text 16px (under it a phone zooms the page to the field) */
  ${R}[data-panel-touch] {
    --msui-row: 40px;
    --msui-touch-target: 40px;
    --msui-selection-bar-height: 48px;
    /* a narrow field's answer is a line longer */
    --panel-answer-lines: 3;
  }
  ${R}[data-panel-touch] :is(button, input, textarea, select) {
    min-height: 40px;
  }
  ${R}[data-panel-touch] :is(input, textarea, select) {
    font-size: 16px;
  }
  ${R}[data-panel-touch] :is(input[type='checkbox'], input[type='radio'], input[type='range'], input[type='color']) {
    min-height: 0;
  }
  ${R} > [data-panel-foot] {
    flex: none;
    min-width: 0;
  }
  ${R} [data-panel-status] {
    display: grid;
    justify-items: start;
    gap: var(--msui-space-2);
    padding-block-start: var(--msui-space-2);
  }
  ${R} [data-panel-status]:not(:has(button, [role='toolbar'], [data-kind])) {
    padding: 0;
  }
}`,
);

/** The focus on an element of the page that takes none by itself, until it leaves. */
function focusPlace(element: HTMLElement) {
  if (!element.hasAttribute('tabindex')) {
    element.tabIndex = -1;
    element.addEventListener('blur', () => element.removeAttribute('tabindex'), { once: true });
  }
  element.focus({ preventScroll: true });
}

export interface MountOptions {
  readonly id: string;
  /** The theme said; none: light or dark, and the surfaces, by the color behind it. */
  readonly theme: ReadonlyState<ThemeName | undefined>;
  /** A landmark of the page by this name. */
  readonly region?: string;
  /** The plugin its keys are for (`own-keys.ts`); none: every key is the page's. */
  readonly keys?: StructPlugin;
  /** Told of a press or a key in it, and on what, before what is pressed. */
  pressed?(on: Element): void;
  /** A panel that scrolls its own parts: as tall as its element says, else `PanelHeight`. */
  readonly fill?: boolean;
}

export interface MountedRoot {
  readonly element: HTMLElement;
  /** Its theme as it shows. */
  readonly theme: ReadonlyState<ThemeName>;
  /** Pressed with a finger (a coarse pointer), as it is now. */
  readonly touch: ReadonlyState<boolean>;
  /** Reads what is behind it again. */
  read(): void;
  render(view: () => Child): void;
  /** Takes it out of the page; the focus in it goes to its place there. */
  dispose(): void;
}

/** A root in `target`, there as this returns, with nothing in it yet. */
export function mountRoot(target: HTMLElement, options: MountOptions): MountedRoot {
  const root = document.createElement('div');
  root.setAttribute(ViewerRoot, '');
  root.setAttribute('data-struct-panel', options.id);
  root.classList.add('msui-root');
  if (options.fill) root.setAttribute('data-panel-fill', '');
  const undo: (() => void)[] = [];
  const page = new State<'light' | 'dark'>('light');
  const theme = derive([options.theme, page], (said, p): ThemeName => said ?? p);
  const themed = derive([options.theme, page], (said, p) => [said, p] as const).subscribe(([said, p]) => {
    root.setAttribute(ThemeAttribute, said ?? p);
    root.toggleAttribute('data-panel-behind', said === undefined && !!root.style.getPropertyValue('--panel-behind'));
  });
  undo.push(() => themed.unsubscribe());
  const coarse = typeof matchMedia === 'function' ? matchMedia('(pointer: coarse)') : undefined;
  const touch = new State(!!coarse?.matches);
  const touched = touch.subscribe((is) => root.toggleAttribute('data-panel-touch', is));
  const pointer = () => touch.set(!!coarse?.matches);
  coarse?.addEventListener('change', pointer);
  undo.push(() => {
    coarse?.removeEventListener('change', pointer);
    touched.unsubscribe();
  });
  if (options.region) {
    root.setAttribute('role', 'region');
    root.setAttribute('aria-label', options.region);
  }
  if (options.pressed) {
    const pressed = (e: Event) => options.pressed!(e.target as Element);
    for (const type of ['pointerdown', 'keydown']) root.addEventListener(type, pressed, true);
  }
  if (options.keys) undo.push(ownKeys(options.keys, root));
  target.append(root);
  const follow = followBehind(root, (color) => {
    root.style.setProperty('--panel-behind', `#${color.toString(16).padStart(6, '0')}`);
    page.set(themeForColor(color) === 'dark' ? 'dark' : 'light');
    root.toggleAttribute('data-panel-behind', options.theme.value === undefined);
  });
  undo.push(() => follow.stop());
  // the styles are adopted where the root is connected, when it is
  root.append(viewerStylesElement());
  return {
    element: root,
    theme,
    touch: touch.asReadonly,
    read: follow.read,
    render: (view) => void undo.push(render(view, root)),
    dispose() {
      const at = (root.getRootNode() as Document | ShadowRoot).activeElement;
      const held = !!at && root.contains(at);
      for (const u of undo.splice(0).reverse()) u();
      root.remove();
      if (held) focusPlace(target);
    },
  };
}
