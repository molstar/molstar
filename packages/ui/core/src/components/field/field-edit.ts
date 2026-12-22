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
  /** The host's value now: one that applies a change later still says the old one. */
  value(): T;
  /** Tells the host the new value. */
  set(value: T): void;
  /**
   * The host's edit (a transaction): every change comes between its `begin` and its `commit` or `cancel`, and a cancel
   * is the host's to undo. None: a cancel sets the value before again.
   */
  readonly gesture?: FieldGesture;
  /** Default `Object.is`. */
  equals?(a: T, b: T): boolean;
  /** Draws `FieldEdit.value` again where the control moved without it (a native range's knob). */
  show?(): void;
}

/** What holds an edit open. */
export type EditHolder = 'pointer' | 'key';

/** An edit from its press to its end (field §3). */
export interface FieldEdit<T> {
  /** What holds it open: a pointer's press or a key's; undefined between edits. */
  readonly by: EditHolder | undefined;
  /** The pointer that holds it: another one's press, moves and release are not this edit's. */
  readonly pointer: number | undefined;
  /** The value as the field shows it: the last one told to a host that has not answered yet, else the host's. */
  value(): T;
  /** A press begins one. A key begins none while something is held; a pointer's press ends what was open. */
  begin(by: EditHolder, pointer?: number): void;
  /**
   * A new value: live in the edit that is open, an edit of its own when none is. False, and nothing set, in the rest of
   * a press that Escape ended: the caller draws the value that holds.
   */
  change(value: T): boolean;
  /** The release: one step. */
  commit(): void;
  /** The pointer lost, the field gone: the value before. */
  cancel(): void;
  /** Draws the value again (`EditedField.show`). */
  show(): void;
}

/** A host silent this long after a release has refused the value: the field shows the host's again. */
const AnswerMs = 1500;

/**
 * The edit of one field, for the current scope: Escape while it is held cancels it and reaches nothing else
 * (`dragEscape`, dom §6), the scope's pause or end cancels it.
 */
export function fieldEdit<T>(field: EditedField<T>): FieldEdit<T> {
  const scope = requireScope('fieldEdit');
  const escape = dragEscape(document);
  const { gesture } = field;
  const equals = field.equals ?? Object.is;
  let by: EditHolder | undefined;
  let pointer: number | undefined;
  // Escape ended it, its press is still held: what it does until its release is no edit
  let spent = false;
  let before: T;
  let changed = false;
  // told to the host and not yet its value, oldest first; `seen` the host's value they were told over
  let told: T[] = [];
  let seen: T;
  let refused: ReturnType<typeof setTimeout> | undefined;

  const value = (): T => {
    const now = field.value();
    if (!told.length) return now;
    if (!equals(now, seen)) {
      seen = now;
      // one of those told: the older ones are past (a host may skip some); any other value is somebody else's
      let i = told.length - 1;
      while (i >= 0 && !equals(told[i], now)) i--;
      told = i < 0 ? [] : told.slice(i + 1);
    }
    return told.length ? told[told.length - 1] : now;
  };
  const tell = (v: T) => {
    if (!told.length) seen = field.value();
    told.push(v);
    // (a host that never answers in a long drag)
    if (told.length > 64) told.shift();
    field.set(v);
    value();
  };
  const awaitAnswer = () => {
    clearTimeout(refused);
    refused = undefined;
    value();
    if (!told.length) return;
    refused = setTimeout(() => {
      if (by) return;
      told = [];
      field.show?.();
    }, AnswerMs);
  };

  const release = () => {
    by = undefined;
    pointer = undefined;
    spent = false;
    escape.release();
  };
  const putBack = () => {
    if (gesture) {
      told = [];
      gesture.cancel();
    } else if (changed && !equals(value(), before)) tell(before);
  };
  const cancel = () => {
    if (!by) return;
    const was = spent;
    release();
    if (!was) putBack();
    awaitAnswer();
  };
  const commit = () => {
    if (!by) return;
    const was = spent;
    release();
    if (!was) gesture?.commit();
    awaitAnswer();
  };
  scope.onActive((active) => {
    if (!active) cancel();
  });
  scope.onCleanup(() => {
    cancel();
    clearTimeout(refused);
  });
  return {
    get by() {
      return by;
    },
    get pointer() {
      return pointer;
    },
    value,
    begin(next, id) {
      if (by && next === 'key') return;
      // a pointer's press whose release never came is cancelled, a key still down has done its step
      if (by === 'key') commit();
      else cancel();
      by = next;
      pointer = id;
      before = value();
      changed = false;
      escape.hold(() => {
        spent = true;
        escape.release();
        putBack();
        field.show?.();
      });
      gesture?.begin();
    },
    change(v) {
      if (spent) return false;
      if (equals(v, value())) return true;
      changed = true;
      if (by) tell(v);
      else {
        gesture?.begin();
        try {
          tell(v);
        } finally {
          gesture?.commit();
          awaitAnswer();
        }
      }
      return true;
    },
    commit,
    cancel,
    show: () => field.show?.(),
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
 * A native range's events as an edit (spread on the `<input type="range">`): `read` its value as it stands. The browser
 * drags the knob whatever the edit says, so the field is drawn again (`EditedField.show`) when the edit is over, and at
 * each move that is not the edit's: Escape ended it, or another finger holds it (two knobs on one track). A press
 * released outside the range sends it no `pointerup` in every browser: its `change` ends it.
 */
export function rangeEvents<T>(edit: FieldEdit<T>, read: () => T) {
  const lane = frameInput<T>((v) => {
    if (!edit.change(v)) edit.show();
  });
  // this range's own press (an edit may be shared by two), and whether it holds the edit still
  let pressed = false;
  let press: number | undefined;
  const mine = () => pressed && edit.by === 'pointer' && edit.pointer === press;
  let waits = false;
  // the last value given and the edit let go whatever the host throws at it (the error goes on to the app)
  const commit = () => {
    pressed = false;
    try {
      lane.flush();
    } finally {
      edit.commit();
      edit.show();
    }
  };
  const cancel = () => {
    pressed = false;
    lane.drop();
    edit.cancel();
    edit.show();
  };
  const isPress = (e: PointerEvent) => mine() && e.pointerId === press;
  const key = endKey(edit);
  const endHeldKey = (e?: KeyboardEvent) => {
    if (edit.by !== 'key') return;
    try {
      lane.flush();
    } finally {
      key(e);
      edit.show();
    }
  };
  return {
    onPointerDown: (e: PointerEvent) => {
      if (e.button > 0) return;
      // another finger holds the edit: this one waits for its own next press
      if (edit.by === 'pointer' && edit.pointer !== e.pointerId && e.pointerType === 'touch') {
        waits = true;
        return;
      }
      lane.drop();
      waits = false;
      pressed = true;
      press = e.pointerId;
      edit.begin('pointer', e.pointerId);
    },
    onPointerMove: (e: PointerEvent) => {
      if (isPress(e) && e.buttons === 0 && e.pointerType !== 'touch') cancel();
    },
    onPointerUp: (e: PointerEvent) => {
      if (isPress(e)) commit();
      else if (waits && e.pointerId !== edit.pointer) edit.show();
    },
    onPointerCancel: (e: PointerEvent) => void (isPress(e) && cancel()),
    onKeyDown: (e: KeyboardEvent) => {
      if (RangeKeys.has(e.key)) {
        waits = false;
        edit.begin('key');
      }
    },
    onKeyUp: (e: KeyboardEvent) => {
      if (RangeKeys.has(e.key)) endHeldKey(e);
    },
    onBlur: () => endHeldKey(),
    onInput: () => (waits ? edit.show() : lane(read())),
    onChange: () => {
      if (mine()) commit();
      else if (waits) {
        waits = false;
        edit.show();
      }
    },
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
      edit.begin('pointer', e.pointerId);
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
        key = undefined;
        try {
          if (moved || from !== `${px},${py}`) handlers.move(k, at());
        } finally {
          edit.commit();
        }
      } else {
        key = undefined;
        edit.cancel();
      }
    },
  });
}
