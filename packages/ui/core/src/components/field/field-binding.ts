/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState } from '@molstar/core/reactive';

/**
 * A field's value as a control sees it: a state of it (narrow: told only when this field changes; `.value` is the
 * current value) and how to change it.
 */
export interface FieldBinding<T = any> {
  readonly value: ReadonlyState<T>;
  set(value: T): void;
  /**
   * The edit's phase (field §3): a press begins it, the sets between are live, the release commits it, Escape or a lost
   * pointer cancels it. A set outside one is an edit of its own. A form's binding opens a transaction on its path (forms, `begin`); a binding
   * made from another passes its parent's on (`within`).
   */
  readonly gesture?: FieldGesture;
}

/** A field's edit from press to release (field §3). */
export interface FieldGesture {
  begin(): void;
  commit(): void;
  cancel(): void;
}

/** A binding made from `parent` (a key of it, a converted value): its gesture is the parent's. */
export function within(parent: FieldBinding, binding: FieldBinding): FieldBinding {
  return parent.gesture ? { ...binding, gesture: parent.gesture } : binding;
}

/** One key of a record field (a group's param, a mapped value's `params`), as a binding of its own. */
export function keyBinding(parent: FieldBinding, key: string): FieldBinding {
  return within(parent, {
    value: derive(parent.value, (v) => v?.[key]),
    set: (x) => parent.set({ ...parent.value.value, [key]: x }),
  });
}

/** What an edit held from a press to its release runs through: a transaction, or anything shaped as one. */
export interface HeldTransaction<T> {
  /** `open` while it takes values: one that ended before its release (a refusal, an undo) takes no more. */
  readonly phase: string;
  update(value: T): unknown;
  commit(): Promise<unknown> | unknown;
  cancel(): Promise<unknown> | unknown;
}

/**
 * A transaction as a field takes one (field §3): `set` is the field's `onChange`, `gesture` its phase. It begins at the
 * first change, not at the press: a press that changes nothing opens nothing.
 */
export function heldEdit<T>(begin: () => HeldTransaction<T>): {
  readonly gesture: FieldGesture;
  set(value: T): void;
} {
  let tx: HeldTransaction<T> | undefined;
  const end = (how: 'commit' | 'cancel') => {
    const t = tx;
    tx = undefined;
    if (t) void t[how]();
  };
  return {
    set(value) {
      tx ??= begin();
      if (tx.phase === 'open') tx.update(value);
    },
    gesture: { begin: () => {}, commit: () => end('commit'), cancel: () => end('cancel') },
  };
}
