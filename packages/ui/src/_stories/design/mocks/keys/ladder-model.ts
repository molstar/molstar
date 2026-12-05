/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { isEditable } from '../../../../dom/index.js';

// The mock of the keys draft's K2 (the Escape ladder): the app declares rungs in order; one Escape runs the first
// active rung and stops, and lights it. An overlay's Escape (taken first, so default-prevented) and a field with
// text (it keeps its own) are not the ladder's.

export interface Rung {
  readonly id: string;
  readonly title: string;
  readonly active: State<boolean>;
}

export class EscapeLadder {
  readonly rungs: readonly Rung[];
  /** The rung the last Escape ran. */
  readonly lit = new State<string | undefined>(undefined);
  readonly said = new State('Nothing run yet');

  constructor(rungs: readonly { id: string; title: string }[]) {
    this.rungs = rungs.map((r) => ({ ...r, active: new State(false) }));
  }

  /** Hears an Escape that nothing before it took; true when a rung ran. */
  handleKey(e: KeyboardEvent): boolean {
    if (e.key !== 'Escape' || e.defaultPrevented || e.isComposing) return false;
    const t = e.target as Element | null;
    // A field with text keeps its own Escape (it empties itself).
    if (t && isEditable(t) && (t as HTMLInputElement).value) return false;
    const rung = this.rungs.find((r) => r.active.value);
    if (!rung) {
      this.lit.set(undefined);
      this.said.set('No rung is active: nothing to back out of');
      return false;
    }
    e.preventDefault();
    rung.active.set(false);
    this.lit.set(rung.id);
    this.said.set(`Escape ran: ${rung.title}`);
    return true;
  }
}
