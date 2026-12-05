/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { Button } from '../components/button/button.js';
import {
  focusables,
  dragHasFiles,
  observeResize,
  onCleanup,
  rememberFocus,
  Show,
  setAttr,
  trapTab,
  watch,
} from '../dom/index.js';
import { classes } from './_generated/shell.module.css.js';
import type { Rect } from './layout.js';
import type { ShellBusy } from './shell-view.js';

// ---------------------------------------------------------------------------------------------------------------------
// Busy and file drop

/**
 * What holds the app (shell §3.6, busy): a scrim and one card, the rest inert (the shell's layout wrapper). A dialog:
 * the focus goes to it (its Cancel, else the card) and stays in it, and goes back when it ends. It follows the current
 * task: its label, its progress, and its Cancel (shown while the current one has `cancel`, and cancelling that one).
 * The card is centred on `over` (the main area: the canvas a render draws), placed again as either resizes, so a
 * panel beside it (the form that started the task) stays in sight; the scrim covers the shell.
 */
export function BusyOverlay(props: {
  busy: ReadonlyState<ShellBusy | undefined>;
  cancel: string;
  over: HTMLElement;
  /** The part of `over` no docked part covers (`ShellModel.free` in `over`, shell §2.1): the card centres on it. */
  free?: ReadonlyState<Rect>;
}) {
  // A new task replacing one (another label) keeps the overlay: shown while there is one.
  const some = derive(props.busy, (b) => !!b);
  const cancellable = derive(props.busy, (b) => !!b?.cancel);
  return (
    <Show when={some} reveal="fade">
      {() => {
        let card!: HTMLElement;
        const restore = rememberFocus();
        onCleanup(() => restore(card));
        queueMicrotask(() => card?.isConnected && (focusables(card)[0] ?? card).focus({ preventScroll: true }));
        const bar = (<span />) as HTMLElement;
        const progress = (
          <div
            class={classes.progress}
            role="progressbar"
            aria-label={derive(props.busy, (x) => x?.label ?? '')}
            data-indeterminate={derive(props.busy, (x) => x?.progress === undefined)}
          >
            {bar}
          </div>
        ) as HTMLElement;
        watch([props.busy], () => {
          const p = props.busy.value?.progress;
          bar.style.width = p === undefined ? '' : `${Math.round(Math.max(0, Math.min(1, p)) * 100)}%`;
          setAttr(
            progress,
            'aria-valuenow',
            p === undefined ? false : String(Math.round(Math.max(0, Math.min(1, p)) * 100)),
          );
        });
        // The card's place: the main area's box in the overlay's (the shell's), read after layout, never from a box
        // with no size (none laid out yet: the whole overlay, centred as before).
        const place = (
          <div class={classes.busyPlace} data-busy-place="">
            <div class={classes.busyCard} tabIndex={-1} ref={(el: HTMLElement) => (card = el)}>
              <div class={classes.busyRow}>
                <span style="flex: 1">{derive(props.busy, (x) => x?.label ?? '')}</span>
                <Show when={cancellable}>
                  {() => (
                    <Button size="sm" onClick={() => props.busy.value?.cancel?.()}>
                      {props.cancel}
                    </Button>
                  )}
                </Show>
              </div>
              {progress}
            </div>
          </div>
        ) as HTMLElement;
        // Placed by its four edges from the overlay's (physical, as the boxes are measured: never over-constrained, so
        // right to left places it the same); a main area with no size: back on the whole overlay, never a stale box.
        const measure = () => {
          const shellBox = place.parentElement?.getBoundingClientRect();
          const area = props.over.getBoundingClientRect();
          if (!shellBox || area.width <= 0 || area.height <= 0) {
            place.style.inset = '';
            return;
          }
          const f = props.free?.value;
          const main = f ? { top: area.top + f.y, left: area.left + f.x, width: f.width, height: f.height } : area;
          const top = main.top - shellBox.top;
          const left = main.left - shellBox.left;
          place.style.inset = `${top}px ${shellBox.width - left - main.width}px ${shellBox.height - top - main.height}px ${left}px`;
        };
        const overlay = (
          <div
            class={classes.busy}
            role="alertdialog"
            aria-modal="true"
            aria-label={derive(props.busy, (x) => x?.label ?? '')}
            onKeyDown={(e: KeyboardEvent) => trapTab(e, card)}
          >
            {place}
          </div>
        ) as HTMLElement;
        queueMicrotask(() => place.isConnected && measure());
        observeResize(props.over, measure)?.observe(overlay);
        if (props.free) watch([props.free], () => place.isConnected && measure());
        return overlay;
      }}
    </Show>
  );
}

/** Files dragged over the shell: an overlay saying what a drop does; dropped, they go to `onDrop`. */
export function FileDrop(props: { onDrop: (files: File[]) => void; label: string; formats?: string }) {
  const over = new State(false);
  let depth = 0;
  const hasFiles = dragHasFiles;
  const target = () => (anchor.parentElement ?? anchor) as HTMLElement;
  const anchor = (<span hidden />) as HTMLElement;
  queueMicrotask(() => {
    const t = target();
    t.addEventListener('dragenter', enter);
    t.addEventListener('dragover', overHandler);
    t.addEventListener('dragleave', leave);
    t.addEventListener('drop', drop);
  });
  const enter = (e: DragEvent) => {
    if (!hasFiles(e)) return;
    depth++;
    over.set(true);
  };
  const overHandler = (e: DragEvent) => {
    if (!hasFiles(e)) return;
    e.preventDefault();
    // A drop opens a copy of the files (the cursor says so), never moves them.
    if (e.dataTransfer) e.dataTransfer.dropEffect = 'copy';
  };
  const leave = () => {
    depth = Math.max(0, depth - 1);
    if (depth === 0) over.set(false);
  };
  const drop = (e: DragEvent) => {
    if (!hasFiles(e)) return;
    depth = 0;
    over.set(false);
    // A view under the drop that took it (prevented its default) handled it: not the shell's too.
    if (e.defaultPrevented) return;
    e.preventDefault();
    const files = [...(e.dataTransfer?.files ?? [])];
    if (files.length) props.onDrop(files);
  };
  onCleanup(() => {
    const t = target();
    t.removeEventListener('dragenter', enter);
    t.removeEventListener('dragover', overHandler);
    t.removeEventListener('dragleave', leave);
    t.removeEventListener('drop', drop);
  });
  return (
    <>
      {anchor}
      <Show when={over}>
        {() => (
          <div class={classes.drop}>
            <div class={classes.dropText}>
              <span>{props.label}</span>
              {props.formats ? <span class={classes.dropFormats}>{props.formats}</span> : null}
            </div>
          </div>
        )}
      </Show>
    </>
  );
}
