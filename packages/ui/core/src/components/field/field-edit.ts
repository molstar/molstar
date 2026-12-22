/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// One edit for every field that a press or a drag changes (field §3): `fieldEdit` is its phase, whatever makes the
// input; `rangeEvents` drives it from a native range, `editDrag` from a pointer dragged over an element.

import { drag, dragEscape, effect, frameState, requireScope } from '../../dom/index.js';
import type { FieldGesture } from './field-binding.js';

/** What a field edits: its value, how to change it, and the host's own edit around the changes. */
export interface EditedField<T> {
  /** The value now. */
  value(): T;
  /** Tells the host the new value. */
  set(value: T): void;
  /**
   * The host's edit (a transaction): every change comes between its `begin` and its `commit` or `cancel`, and a cancel
   * is the host's to undo. None: a cancel sets the value before again.
   */
  readonly gesture?: FieldGesture;
  /** Whether the host holds a value already, so it is not set again (default: `Object.is`). */
  holds?(value: T): boolean;
}

/** An edit from its press to its end (field §3). */
export interface FieldEdit<T> {
  /** What holds it open: a pointer's press or a key's; undefined between edits. */
  readonly by: 'pointer' | 'key' | undefined;
  /** A press begins one. A key begins none while something is held; a pointer's press ends what was open. */
  begin(by: 'pointer' | 'key'): void;
  /**
   * A new value: live in the edit that is open, an edit of its own when none is. False, and nothing set, in the rest of
   * a press that Escape ended: the caller draws the value that holds.
   */
  change(value: T): boolean;
  /** The release: one step. */
  commit(): void;
  /** The pointer lost, the field gone: the value before. */
  cancel(): void;
}

/**
 * The edit of one field, for the current scope: Escape while it is held cancels it and reaches nothing else
 * (`dragEscape`, dom §6), the scope's pause or end cancels it.
 */
export function fieldEdit<T>(field: EditedField<T>): FieldEdit<T> {
  const scope = requireScope('fieldEdit');
  const escape = dragEscape(document);
  const { gesture } = field;
  const holds = field.holds ?? ((v: T) => Object.is(v, field.value()));
  let by: 'pointer' | 'key' | undefined;
  // Escape ended it, its press is still held: what it does until its release is no edit
  let spent = false;
  let before: T;
  let changed = false;
  const release = () => {
    by = undefined;
    spent = false;
    escape.release();
  };
  const putBack = () => {
    if (gesture) gesture.cancel();
    else if (changed && !holds(before)) field.set(before);
  };
  const cancel = () => {
    if (!by) return;
    const was = spent;
    release();
    if (!was) putBack();
  };
  const commit = () => {
    if (!by) return;
    const was = spent;
    release();
    if (!was) gesture?.commit();
  };
  scope.onActive((active) => {
    if (!active) cancel();
  });
  scope.onCleanup(cancel);
  return {
    get by() {
      return by;
    },
    begin(next) {
      if (by && next === 'key') return;
      // a pointer's press whose release never came is cancelled, a key still down has done its step
      if (by === 'key') commit();
      else cancel();
      by = next;
      before = field.value();
      changed = false;
      escape.hold(() => {
        spent = true;
        escape.release();
        putBack();
      });
      gesture?.begin();
    },
    change(value) {
      if (spent) return false;
      if (holds(value)) return true;
      changed = true;
      if (by) field.set(value);
      else {
        gesture?.begin();
        field.set(value);
        gesture?.commit();
      }
      return true;
    },
    commit,
    cancel,
  };
}

const Modifiers = new Set(['Shift', 'Control', 'Alt', 'Meta']);

/** The end of a key's edit: its keyup, or the focus gone from what it was pressed on (its keyup goes elsewhere). */
export function endKey(edit: FieldEdit<any>): (e?: Event) => void {
  return (e) => {
    if (edit.by === 'key' && !Modifiers.has((e as KeyboardEvent | undefined)?.key ?? '')) edit.commit();
  };
}

/**
 * Input published in the frame lane (dom §3: input events come several a frame; a set may update a drawing of the
 * scene): called, it keeps the latest and the frame sets it. `flush` sets it now, `drop` never.
 */
export function frameInput<T>(set: (v: T) => void): ((v: T) => void) & { flush(): void; drop(): void } {
  let pending = false;
  let latest: T;
  // Never equal: only what was offered since the last frame is published, so a drag back to the last dragged value after
  // a change from elsewhere is set again, and a resume sets nothing stale.
  const offered = frameState(0, () => false);
  const flush = () => {
    if (!pending) return;
    pending = false;
    set(latest);
  };
  effect(offered, flush);
  return Object.assign(
    (v: T) => {
      pending = true;
      latest = v;
      offered.offer(0);
    },
    { flush, drop: () => void (pending = false) },
  );
}

/** The keys that move a native range. */
const RangeKeys = new Set(['ArrowLeft', 'ArrowRight', 'ArrowUp', 'ArrowDown', 'Home', 'End', 'PageUp', 'PageDown']);

/**
 * A native range's events as an edit (spread on the `<input type="range">`): `read` its value as it stands, `show` puts
 * the value that holds back in it. The browser drags the knob whatever the edit says, so the knob is put back when the
 * edit is over. A press released outside the range sends it no `pointerup` in every browser: its `change` ends it.
 */
export function rangeEvents<T>(edit: FieldEdit<T>, read: () => T, show: () => void) {
  const lane = frameInput<T>((v) => {
    if (!edit.change(v)) show();
  });
  const commit = () => {
    lane.flush();
    edit.commit();
    show();
  };
  const cancel = () => {
    lane.drop();
    edit.cancel();
    show();
  };
  // the pointer that holds it: another finger's press, moves and release are not this drag's
  let pointer = -1;
  const pointed = (e?: PointerEvent) => edit.by === 'pointer' && (!e || e.pointerId === pointer);
  const key = endKey(edit);
  return {
    onPointerDown: (e: PointerEvent) => {
      if (e.button > 0 || (pointed() && e.pointerId !== pointer && e.pointerType === 'touch')) return;
      lane.drop();
      pointer = e.pointerId;
      edit.begin('pointer');
    },
    onPointerMove: (e: PointerEvent) => {
      if (pointed(e) && e.buttons === 0 && e.pointerType !== 'touch') cancel();
    },
    onPointerUp: (e: PointerEvent) => void (pointed(e) && commit()),
    onPointerCancel: (e: PointerEvent) => void (pointed(e) && cancel()),
    onKeyDown: (e: KeyboardEvent) => {
      if (RangeKeys.has(e.key)) edit.begin('key');
    },
    onKeyUp: (e: KeyboardEvent) => {
      if (edit.by !== 'key' || !RangeKeys.has(e.key)) return;
      lane.flush();
      key(e);
      show();
    },
    onBlur: () => {
      if (edit.by !== 'key') return;
      lane.flush();
      key();
      show();
    },
    onInput: () => lane(read()),
    onChange: () => void (pointed() && commit()),
  };
}

/** A place on an element: x from its left, y from its bottom, as fractions (past an edge: below 0 or above 1). */
export interface EditPoint {
  readonly x: number;
  readonly y: number;
}

/**
 * A pointer dragged over an element as an edit: `start` picks what a press drags (its key; undefined: none, and it may
 * change the value itself, a step of its own), `begun` runs once the edit is open, `move` takes each place, once a frame
 * (dom §3), and where it is let go (with `snap` the press's own too). The element's box is read at each step: a panel
 * that scrolls under a drag does not shift the values. A `start` that moves the focus itself prevents the press's own.
 */
export function editDrag<K>(
  el: HTMLElement | SVGElement,
  edit: FieldEdit<any>,
  handlers: {
    start(e: PointerEvent, at: EditPoint): K | undefined;
    begun?(key: K, at: EditPoint): void;
    move(key: K, at: EditPoint): void;
  },
  options: { snap?: boolean } = {},
): void {
  let px = 0;
  let py = 0;
  // where it was pressed: let go there, with nothing moved, it changes nothing
  let from = '';
  let moved = false;
  let key: K | undefined;
  const at = (): EditPoint => {
    const r = el.getBoundingClientRect();
    return { x: (px - r.left) / (r.width || 1), y: 1 - (py - r.top) / (r.height || 1) };
  };
  const lane = frameInput<void>(() => {
    if (key !== undefined && edit.by) handlers.move(key, at());
  });
  drag(el, {
    start: (e) => {
      if (e.button !== 0) return undefined;
      px = e.clientX;
      py = e.clientY;
      const k = handlers.start(e, at());
      if (k === undefined) return undefined;
      key = k;
      moved = !!options.snap;
      from = `${px},${py}`;
      edit.begin('pointer');
      handlers.begun?.(k, at());
      if (options.snap) handlers.move(k, at());
      return k;
    },
    move: (e) => {
      px = e.clientX;
      py = e.clientY;
      moved = true;
      lane();
    },
    end: (k, how, e) => {
      lane.drop();
      if (how === 'up' && e) {
        px = e.clientX;
        py = e.clientY;
        if (moved || from !== `${px},${py}`) handlers.move(k, at());
        edit.commit();
      } else edit.cancel();
      key = undefined;
    },
  });
}
