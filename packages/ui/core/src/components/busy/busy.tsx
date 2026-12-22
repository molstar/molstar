/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { focusables, observeResize, onCleanup, rememberFocus, Show, setAttr, trapTab, watch } from '../../dom/index.js';
import { Button } from '../button/button.js';
import { classes } from './_generated/busy.module.css.js';

/** A task that holds what the overlay covers: a label, a progress 0–1 (none: indeterminate), a cancel. */
export interface Busy {
  readonly label: string;
  readonly progress?: number;
  cancel?(): void;
}

/**
 * What holds the app (shell §3.6, busy): a scrim and one card; the host makes the rest inert. A dialog:
 * the focus goes to it (its Cancel, else the card) and stays in it, and goes back when it ends. It follows the current
 * task: its label, its progress, and its Cancel (shown while the current one has `cancel`, and cancelling that one).
 * The card is centred on `over` (the content the task draws), placed again as either resizes, so a panel beside it (the
 * form that started the task) stays in sight; the scrim covers the parent.
 */
export function BusyOverlay(props: {
  busy: ReadonlyState<Busy | undefined>;
  cancel: string;
  over: HTMLElement;
  /** The part of `over` that nothing covers, in its px (shell §2.1, the free rectangle): the card centres on it. */
  free?: ReadonlyState<{ readonly x: number; readonly y: number; readonly width: number; readonly height: number }>;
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
        // The card's place: `over`'s box in the overlay's, read after layout, never from a box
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
        // right to left places it the same); an `over` with no size: back on the whole overlay, never a stale box.
        const measure = () => {
          const box = place.parentElement?.getBoundingClientRect();
          const area = props.over.getBoundingClientRect();
          if (!box || area.width <= 0 || area.height <= 0) {
            place.style.inset = '';
            return;
          }
          const f = props.free?.value;
          const main = f ? { top: area.top + f.y, left: area.left + f.x, width: f.width, height: f.height } : area;
          const top = main.top - box.top;
          const left = main.left - box.left;
          place.style.inset = `${top}px ${box.width - left - main.width}px ${box.height - top - main.height}px ${left}px`;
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
