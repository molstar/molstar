/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { DomHost } from '@molstar/ui/dom/host';

// A finger held still (_spec/models.md "Lenses", When it shows): it hovers from there until it lifts, for who asks for it
// (the lenses). Its press then has no effect: the input drops its drag.

/** How long a finger is still before it is held, ms, and how far it may stray meanwhile, px. */
const HoldMs = 400;
const HoldSlop = 8;

export class FingerHold {
  /** A finger is held: it hovers until it lifts. */
  held = false;
  /** What a hold does (the lens shown at once); undefined: a hold is a press as any. */
  onHold: (() => void) | undefined;
  /** The held finger lifted, before what it was over goes. */
  onLift: (() => void) | undefined;
  private _timer: unknown;
  private _x = 0;
  private _y = 0;

  /** A finger went down: `begin` once it was still long enough, false where it cannot be held (a window's drag). */
  start(x: number, y: number, begin: () => boolean): void {
    this.stop();
    if (!this.onHold) return;
    this._x = x;
    this._y = y;
    this._timer = DomHost.setTimeout(() => {
      this._timer = undefined;
      if (!begin()) return;
      this.onHold?.();
    }, HoldMs);
  }

  /** It moved: too far to be still. */
  moved(x: number, y: number): void {
    if (this._timer !== undefined && Math.max(Math.abs(x - this._x), Math.abs(y - this._y)) >= HoldSlop) this.stop();
  }

  stop(): void {
    if (this._timer === undefined) return;
    DomHost.clearTimeout(this._timer);
    this._timer = undefined;
  }

  /** It lifted; true when it was held (it is no click). */
  lift(): boolean {
    this.stop();
    if (!this.held) return false;
    this.held = false;
    this.onLift?.();
    return true;
  }
}
