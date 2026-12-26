/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// When a spinner shows (action §5): the one timing for every part. DOM-free: the timers are the host's (`DomHost`).

import { type ReadonlyState, State } from '@molstar/core/reactive';
import { DomHost } from '../../dom/host.js';
import { heard, onCleanup } from '../../dom/index.js';

/** The waits (ms), for every part; an app may set them before it draws. */
export const SpinnerTiming = {
  /** From the start of the work to the spinner: what ends sooner never flashes one. The control's own answer is at once. */
  wait: 150,
  /** Once shown, at least so long: seen, not a blink. */
  least: 400,
};

/** Whether the spinner of what is `busy` shows, in the current scope: after `wait`, then at least for `least`. */
export function spinnerShown(busy: ReadonlyState<boolean>): ReadonlyState<boolean> {
  const shown = new State(false);
  let timer: unknown;
  let since = 0;
  const set = (on: boolean) => {
    if (on) since = DomHost.now();
    shown.set(on);
  };
  const tell = () => {
    DomHost.clearTimeout(timer);
    const on = busy.value;
    if (on === shown.value) return;
    const ms = on ? SpinnerTiming.wait : since + SpinnerTiming.least - DomHost.now();
    if (ms > 0) timer = DomHost.setTimeout(() => set(on), ms);
    else set(on);
  };
  heard([busy], tell);
  onCleanup(() => DomHost.clearTimeout(timer));
  tell();
  return shown.asReadonly;
}
