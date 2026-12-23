/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ReadonlyState } from '@molstar/core/reactive';
import { type Child, focusables, getScope, Kept, onActive, onCleanup, watch } from '../dom/index.js';
import type { ViewRef } from './layout.js';
import type { ShellModel, ViewPlacement } from './shell-model.js';
import type { ViewBodies } from './view-bodies.js';
import { ViewFrame, type ViewFrameProps } from './view-frame.js';
import type { viewMenu } from './view-menu.js';

/**
 * A frame showing `ref`'s kept body (shell §3.1): the body taken from `bodies` the first time it shows, in a `Kept` (dom
 * §1), given back when the frame goes. While `open` is false the body is hidden and paused, the header stays (a group
 * folded to its header); it pauses with the frame too (the column hidden with the rail). Hidden with the focus in it,
 * the focus goes to the header's fold button, else its first control.
 */
export function KeptFrame(props: {
  shell: ShellModel;
  bodies: ViewBodies;
  ref: ViewRef;
  placement: ViewPlacement;
  head?: 'rail' | 'header' | 'none';
  tabs?: Child;
  menu?: () => ReturnType<typeof viewMenu>;
  onClose?: () => void;
  fold?: ViewFrameProps['fold'];
  back?: ViewFrameProps['back'];
  headerRef?: (el: HTMLElement) => void;
  /** While false, the body is hidden and paused, the header stays (a folded tab group). */
  open?: ReadonlyState<boolean>;
  /** Where the focus goes when the body hides with the focus in it (default: the header's fold button, else its first control). */
  returnFocus?: () => HTMLElement | null | undefined;
}) {
  const def = props.shell.view(props.ref);
  if (!def) return null;
  const token = {};
  let header: HTMLElement | undefined;
  const body = (
    <Kept
      when={props.open ?? true}
      returnFocus={
        props.returnFocus ??
        (() => header && (header.querySelector<HTMLElement>('[data-fold]') ?? focusables(header)[0]))
      }
    >
      {() => {
        // The body's activity is the kept part's: paused while hidden and with the frame (dom §1).
        const scope = getScope()!;
        const sync = () => props.bodies.setActive(props.ref, token, scope.active);
        const el = props.bodies.take(props.ref, token, props.placement, sync);
        onActive(sync);
        onCleanup(() => props.bodies.release(props.ref, token));
        return el ?? null;
      }}
    </Kept>
  );
  return (
    <ViewFrame
      shell={props.shell}
      ref={props.ref}
      def={def}
      placement={props.placement}
      head={props.head}
      tabs={props.tabs}
      menu={props.menu}
      onClose={props.onClose}
      fold={props.fold}
      back={props.back}
      menuButton={props.bodies.ui.menuButton}
      headerRef={(el) => {
        header = el;
        props.headerRef?.(el);
      }}
      body={body}
    />
  );
}

/**
 * A `returnFocus` whose place is drawn only after the part hides (dom §7: a folded band's button, the controls' toggle):
 * the focus goes to the part's nearest focusable ancestor meanwhile, then, once `source` changes, to `target()`.
 */
export function focusOnceDrawn(
  source: ReadonlyState<unknown>,
  target: () => HTMLElement | null | undefined,
): () => undefined {
  let pending = false;
  watch([source], () => {
    if (!pending) return;
    pending = false;
    target()?.focus({ preventScroll: true });
  });
  return () => {
    pending = true;
    return undefined;
  };
}
