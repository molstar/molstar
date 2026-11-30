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
   * The edit's phase (params §2): a press begins it, the sets between are live, the release commits it, a
   * `pointercancel` or Escape cancels it. A form's binding opens a transaction on its path (forms, `begin`); a binding
   * made from another passes its parent's on (`within`).
   */
  readonly gesture?: FieldGesture;
}

/** A field's edit from press to release (params §2). */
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
