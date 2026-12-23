/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the last input was (input §1): whether the pointer event in hand came of a move, or of the page changing under a
// pointer at rest, and the key pressed last, if nothing was pressed since. One set of listeners a document.

import { requireScope } from '../dom/index.js';

/** What a part asks of the last input, in its own scope (input §1). */
export interface InputRest {
  /**
   * Whether the pointer event in hand came of the pointer's own move; false for one the browser sends because what lies
   * under a resting pointer changed. Read in a pointer event's listener. A touch has no rest: always true.
   */
  readonly moved: boolean;
  /**
   * The key pressed last (`KeyboardEvent.key`; not a modifier alone), if no press of a pointer came since: how the
   * focus got where it is.
   */
  readonly lastKey: string | undefined;
  /**
   * The pointer came over `el` (called in its `pointerover` or `pointerenter`): `fn` runs now when it moved there, else
   * at its first move over it. Never when it is pressed or leaves first. One wait at a time: a new one replaces it.
   */
  over(el: Element, fn: () => void): void;
}

interface Wait {
  readonly el: Element;
  readonly fn: () => void;
}

interface Tracked {
  users: number;
  moved: boolean;
  lastKey: string | undefined;
  /** What waits for the pointer's first move, by its user. */
  readonly waits: Map<InputRest, Wait>;
  readonly detach: () => void;
}

const documents = new WeakMap<Document, Tracked>();
/** What a paused scope is told: nothing is known, nothing waits. */
const Unknown: Tracked = { users: 0, moved: false, lastKey: undefined, waits: new Map(), detach: () => {} };
const Modifiers = new Set(['Shift', 'Control', 'Alt', 'Meta', 'CapsLock']);

function attach(doc: Document): Tracked {
  let x = 0;
  let y = 0;
  // `new`: where the pointer is was learned from an event that may be the page's; a move that follows it is a move
  let place: 'unknown' | 'new' | 'known' = 'unknown';
  const onPointer = (event: Event) => {
    const e = event as PointerEvent;
    if (e.pointerType === 'touch') {
      at.moved = true;
      return;
    }
    // by the place, not the event: some browsers send moves too when the page changes under the pointer
    const other = place !== 'unknown' && (e.clientX !== x || e.clientY !== y);
    at.moved = other || (place !== 'known' && e.type === 'pointermove');
    if (at.moved) place = 'known';
    else if (place === 'unknown') place = 'new';
    x = e.clientX;
    y = e.clientY;
    if (!at.waits.size) return;
    const path = e.composedPath();
    for (const [user, w] of [...at.waits]) {
      if (path.includes(w.el) && !at.moved) continue;
      at.waits.delete(user);
      if (path.includes(w.el)) w.fn();
    }
  };
  const onPress = () => {
    at.lastKey = undefined;
    at.waits.clear();
  };
  const onKey = (e: Event) => {
    const { key } = e as KeyboardEvent;
    if (!Modifiers.has(key)) at.lastKey = key;
  };
  // the capture: known before any part's own listener asks
  const options = { capture: true, passive: true };
  const heard: readonly (readonly [string, (e: Event) => void])[] = [
    ['pointerover', onPointer],
    ['pointermove', onPointer],
    ['pointerdown', onPress],
    ['keydown', onKey],
  ];
  for (const [type, fn] of heard) doc.addEventListener(type, fn, options);
  const at: Tracked = {
    users: 0,
    moved: false,
    lastKey: undefined,
    waits: new Map(),
    detach: () => {
      for (const [type, fn] of heard) doc.removeEventListener(type, fn, options);
    },
  };
  return at;
}

/** The last input of a document (input §1), followed while the current scope is active. */
export function inputRest(doc: Document = document): InputRest {
  const scope = requireScope('inputRest');
  // while the scope is paused nothing is heard for it; the last one gone, what was known is dropped
  let at = Unknown;
  const use = (active: boolean) => {
    if (active === (at !== Unknown)) return;
    if (active) {
      at = documents.get(doc) ?? attach(doc);
      documents.set(doc, at);
      at.users++;
      return;
    }
    const was = at;
    at = Unknown;
    was.waits.delete(rest);
    if (--was.users > 0) return;
    was.detach();
    documents.delete(doc);
  };
  const rest: InputRest = {
    get moved() {
      return at.moved;
    },
    get lastKey() {
      return at.lastKey;
    },
    over(el, fn) {
      at.waits.delete(rest);
      if (at.moved) fn();
      else if (at !== Unknown) at.waits.set(rest, { el, fn });
    },
  };
  scope.onActive(use);
  scope.onCleanup(() => use(false));
  return rest;
}
