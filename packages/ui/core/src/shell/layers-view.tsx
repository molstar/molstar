/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { dismissable } from '../components/popover/dismiss.js';
import {
  bind,
  deepActiveElement,
  focusables,
  focusedByKeyboard,
  onCleanup,
  rememberFocus,
  setStyle,
  Show,
  trapTab,
} from '../dom/index.js';
import { classes } from './_generated/layers.module.css.js';
import { DefaultColumnSize, rightColumn } from './layout.js';
import { type ShellModel, type ShellViewDef } from './shell-model.js';
import { KeptFrame } from './kept-frame.js';
import type { PartView } from './part-view.js';
import type { ViewBodies } from './view-bodies.js';

/**
 * Where the focus goes when a layer opens (shell §4, WAI-ARIA dialog): the first control of its content, never its
 * header's (its ✕ would be pressed by the next Enter; a modal's content puts its least destructive action first). With
 * `content: false` (a card opened by a press, not from the keyboard) or no control in the content, the layer itself
 * (no ring: nothing was chosen).
 */
export function focusInitial(layer: HTMLElement, content: boolean): void {
  const body = layer.querySelector('[data-msui-view] > :not(header)');
  const first = content && body ? focusables(body)[0] : undefined;
  if (first) {
    first.focus({ preventScroll: true });
    return;
  }
  if (!layer.hasAttribute('tabindex')) layer.tabIndex = -1;
  layer.focus({ preventScroll: true });
}

// ---------------------------------------------------------------------------------------------------------------------
// Layers: the card, the page, the modal

/**
 * The card (shell §3.6): one at a time, in the right column's place (over its groups, the rail beside it), full height; it
 * closes on its ✕, Escape, or a press outside it, the main area included (not a persistent card).
 */
export function CardHost(props: { shell: ShellModel; bodies: ViewBodies }) {
  const { shell } = props;
  const column = columnWidth(shell);
  return (
    <div class={classes.cardSlot} style={derive(column, (w) => `--msui-shell-card: ${w}px;`)}>
      <Show when={shell.card} reveal="side">
        {(open) => {
          let el!: HTMLElement;
          const restore = rememberFocus(() => open.anchor as HTMLElement | undefined);
          onCleanup(() => restore(el));
          dismissable({
            layer: () => el,
            anchor: open.anchor,
            close: () => shell.close(open.ref),
            outside: !open.def.persistent,
            // Escape anywhere is the card's, not in a text field, a window or a dialog: that one's (the shared rule,
            // shell §4 Escape); the focus back on its anchor.
          });
          // Back (shell §3.6): to the card it was opened from, by its button; a key is the host's (`view.back`).
          // Its target follows the registrations: none left, Back hides.
          const target = derive(shell.views, () => shell.backTarget(open)?.ref);
          const back = open.back && { target, go: () => shell.back() };
          el = (
            <div class={classes.card} data-card={open.ref} data-tip-edge="" data-msui-region="">
              <KeptFrame
                shell={shell}
                bodies={props.bodies}
                ref={open.ref}
                placement="card"
                onClose={() => shell.close(open.ref)}
                back={back}
              />
            </div>
          ) as HTMLElement;
          bindCardWidth(el, shell, open.def, column);
          // Into the card when it was opened from the keyboard (its first control); else the card itself.
          const byKeyboard = focusedByKeyboard(open.anchor);
          queueMicrotask(() => {
            if (el.isConnected && !el.contains(deepActiveElement() ?? null)) focusInitial(el, byKeyboard);
          });
          return el;
        }}
      </Show>
    </div>
  );
}

/** The page (shell §3.6): opaque over the main area, its own header; Escape or ✕ close it, the focus goes back. */
export function PageHost(props: { shell: ShellModel; bodies: ViewBodies }) {
  const { shell } = props;
  return (
    <Show when={derive(shell.page, (p) => p)} reveal="fade">
      {(open) => {
        let el!: HTMLElement;
        const restore = rememberFocus(() => open.anchor as HTMLElement | undefined);
        onCleanup(() => restore(el));
        dismissable({ layer: () => el, close: () => shell.close(open.ref), outside: false, ownsKey: () => true });
        el = (
          <div class={classes.page} role="region" aria-label={open.def.title} tabIndex={-1}>
            <KeptFrame
              shell={shell}
              bodies={props.bodies}
              ref={open.ref}
              placement="page"
              onClose={() => shell.close(open.ref)}
            />
          </div>
        ) as HTMLElement;
        queueMicrotask(() => el.isConnected && el.focus({ preventScroll: true }));
        return el;
      }}
    </Show>
  );
}

/** The modal (shell §3.6): over the whole shell with a scrim; Tab stays in it, the rest is inert; Escape or ✕ close it. */
export function ModalHost(props: { shell: ShellModel; bodies: ViewBodies }) {
  const { shell } = props;
  return (
    <Show when={shell.modal} reveal="fade">
      {(open) => {
        let el!: HTMLElement;
        const restore = rememberFocus(() => open.anchor as HTMLElement | undefined);
        onCleanup(() => restore(el));
        dismissable({ layer: () => el, close: () => shell.close(open.ref), outside: false, ownsKey: () => true });
        const scrim = (
          <div class={classes.scrim}>
            <div
              class={classes.modal}
              role="dialog"
              aria-modal="true"
              aria-label={open.def.title}
              ref={(m: HTMLElement) => (el = m)}
              onKeyDown={(e: KeyboardEvent) => trapTab(e, el)}
            >
              <KeptFrame
                shell={shell}
                bodies={props.bodies}
                ref={open.ref}
                placement="modal"
                onClose={() => shell.close(open.ref)}
              />
            </div>
          </div>
        ) as HTMLElement;
        // The rest of the shell is inert while it is open (the shell's layout wrapper, `ShellView`).
        queueMicrotask(() => el.isConnected && focusInitial(el, true));
        return scrim;
      }}
    </Show>
  );
}

// A card's width (shell §3.6): the right column's, or its own (`cardWidth`) at least the column's and at most half the
// shell's measured width. Computed from the model, so it holds without a container query and headless.

/** The right column's width: the card's place (its default width). */
export function columnWidth(shell: ShellModel): ReadonlyState<number> {
  return derive(shell.layout, (l) => {
    const col = rightColumn(l);
    return col && l.rail && (col.kind === 'group' || col.kind === 'split')
      ? (col.size ?? DefaultColumnSize)
      : DefaultColumnSize;
  });
}

/** A card's own width: at least the column's, at most half the shell (unmeasured: its own). */
export function ownCardWidth(own: number, column: number, shellWidth: number): number {
  const most = shellWidth > 0 ? Math.floor(shellWidth / 2) : own;
  return Math.max(column, Math.min(own, most));
}

/** Writes a card's own width on its element while it shows (nothing for a card without one: the column's, by CSS). */
function bindCardWidth(el: HTMLElement, shell: ShellModel, def: ShellViewDef, column: ReadonlyState<number>) {
  const own = def.cardWidth;
  if (!own) return;
  bind(
    derive([column, shell.width], (c, w) => ownCardWidth(own, c, w)),
    (px) => setStyle(el, 'width', `${px}px`),
  );
}

/** The layers' part drawn (shell §2.2): the card over the right column, the page over the main area, the modal over all. */
export const layersView: PartView = {
  dock: ({ shell, bodies }) => <CardHost shell={shell} bodies={bodies} />,
  cover: ({ shell, bodies }) => <PageHost shell={shell} bodies={bodies} />,
  over: ({ shell, bodies }) => <ModalHost shell={shell} bodies={bodies} />,
};
