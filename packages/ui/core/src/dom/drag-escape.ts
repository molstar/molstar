/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { requireScope } from './scope.js';
import { on } from './scoped.js';

// Escape while something is dragged (dom §6): the drag's alone, whatever is open around it.

/** A document's drags that Escape cancels, the last begun last, and its one listener. */
interface Drags {
  readonly cancels: (() => void)[];
  users: number;
  /** The Escape that cancelled one is still held: its repeats are its own. */
  held: boolean;
  readonly detach: () => void;
}

const byDocument = new WeakMap<Document, Drags>();

function attach(doc: Document): Drags {
  // the window's capture: before every listener of the document (a layer's dismissal, the app's Escape ladder)
  const target: EventTarget = doc.defaultView ?? doc;
  const onKey = (event: Event) => {
    const e = event as KeyboardEvent;
    // (one that ends an IME composition is the composition's: a text's edit is held while it is typed)
    if (e.key !== 'Escape' || e.isComposing) return;
    if (!e.repeat) drags.held = false;
    const cancel = drags.cancels[drags.cancels.length - 1];
    if (!cancel && !drags.held) return;
    e.preventDefault();
    e.stopImmediatePropagation();
    if (!cancel) return;
    drags.held = true;
    cancel();
  };
  target.addEventListener('keydown', onKey, true);
  const drags: Drags = {
    cancels: [],
    users: 0,
    held: false,
    detach: () => target.removeEventListener('keydown', onKey, true),
  };
  return drags;
}

const Began = 'msui-drag-began';

/** The drag that began last in a document: whether it is on still. */
const last = new WeakMap<Document, () => boolean>();

/**
 * Says that a pointer's drag began in `doc` (dom §6), to whatever a press under way would else show (a tip). `isOn`:
 * whether it is on still, asked when it matters, so however it ends it has ended.
 */
export function dragBegan(doc: Document, isOn: () => boolean): void {
  last.set(doc, isOn);
  doc.dispatchEvent(new Event(Began));
}

/** Whether a pointer drags something in `doc` now. */
export function isDragging(doc: Document): boolean {
  return last.get(doc)?.() ?? false;
}

/** Hears every drag that begins in `doc`, for the current scope's life; returns its removal. */
export function onDragBegan(doc: Document, fn: () => void): () => void {
  return on(doc, Began, fn);
}

/** What a gesture tells of its drag (`dragEscape`). */
export interface DragEscape {
  /**
   * A drag begins: Escape calls `cancel`, until `release`. `pointer` (default true): a pointer's, said to the document
   * (`dragBegan`); an edit held by a key or by typing is no drag.
   */
  hold(cancel: () => void, pointer?: boolean): void;
  /** The drag ended, however. */
  release(): void;
}

/**
 * Escape during a drag is the drag's (dom §6): while one is held, the key cancels it (the last begun) and goes nowhere
 * else, its repeats neither; the next Escape is whatever is open's. One listener a document, there while a gesture that
 * asked for it lives (the current scope's), so a press attaches nothing.
 */
export function dragEscape(doc: Document): DragEscape {
  const scope = requireScope('dragEscape');
  let drags = byDocument.get(doc);
  if (!drags) byDocument.set(doc, (drags = attach(doc)));
  const of = drags;
  of.users++;
  let mine: (() => void) | undefined;
  const release = () => {
    const i = mine ? of.cancels.lastIndexOf(mine) : -1;
    if (i >= 0) of.cancels.splice(i, 1);
    mine = undefined;
  };
  scope.onCleanup(() => {
    release();
    if (--of.users > 0) return;
    of.detach();
    byDocument.delete(doc);
  });
  return {
    hold(cancel, pointer = true) {
      release();
      const held = () => cancel();
      mine = held;
      of.cancels.push(held);
      if (pointer) dragBegan(doc, () => mine === held);
    },
    release,
  };
}
