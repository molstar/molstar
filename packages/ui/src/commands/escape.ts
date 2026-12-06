/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Escape ladder (shell §4): the app's rungs in its order; one Escape runs the first active rung and stops. It hears
// only an Escape nothing took before it: the dismissal rule's overlays (they take it at the document's capture and
// prevent its default) and a field that claims it (`data-msui-escape="own"`). DOM-free: the root is any event target.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import type { KeyEventLike } from './keys.js';

/** A rung of an Escape ladder (shell §4): active while it has something to undo, run once a press. */
export interface EscapeRung {
  readonly id: string;
  /** What `say` names when it runs (default its id). */
  readonly title?: string;
  /**
   * Heard with the focus on nothing too (shell §4): an Escape at the document while the page's body has the focus, when
   * the ladder's `unfocused` takes it. Why: a press on a canvas leaves the focus on the body, and what it put over the
   * content must still go on Escape.
   */
  readonly unfocused?: boolean;
  active(): boolean;
  run(): void;
}

export interface EscapeLadderOptions {
  /**
   * Whether an Escape at the document with the focus on nothing is this ladder's (only its `unfocused` rungs hear it):
   * the shell's `inOwnUi` (the pointer over its UI, EC-240). Without it, the ladder hears only its root's.
   */
  unfocused?(e: KeyboardEvent): boolean;
}

export interface EscapeLadder {
  /** The id of the rung the last Escape ran. */
  readonly ran: ReadonlyState<string | undefined>;
  /**
   * The rung run, named for the status (its title, else its id); the same rung again toggles a trailing no-break space,
   * so a live region says it again (as `StatusModel.spoken`).
   */
  readonly say: ReadonlyState<string>;
  /** Runs the first active rung for an Escape nothing took; true when one ran (the event's default prevented). */
  handle(e: KeyboardEvent): boolean;
  dispose(): void;
}

/** The attribute a field claims Escape with (`EscapeClaim`, `components/popover/dismiss.ts`). */
const Claim = 'data-msui-escape';

/** Does a field on the event's path claim its Escape (`data-msui-escape="own"`)? */
function claimed(e: KeyEventLike): boolean {
  const path = e.composedPath?.() ?? [];
  for (const n of path) {
    const get = (n as { getAttribute?(name: string): string | null }).getAttribute;
    if (typeof get === 'function' && get.call(n, Claim) === 'own') return true;
  }
  return false;
}

/** An Escape the ladder may hear: not taken, not ending a composition, not claimed by a field. */
function free(e: KeyEventLike): boolean {
  return e.key === 'Escape' && !e.defaultPrevented && !e.isComposing && !claimed(e);
}

type Target = EventTarget & { readonly ownerDocument?: (EventTarget & Partial<Document>) | null };

/**
 * The app's Escape ladder over `root` (shell §4): its keydowns' Escape, after the dismissal rule and a field's own, runs
 * the first active rung and stops; none active, nothing (the key goes on). `rungs` may be a getter (an order that
 * follows the app). With `unfocused`, an Escape at the document while nothing has the focus runs the first active rung
 * if it is `unfocused`.
 */
export function escapeLadder(
  root: Target,
  rungs: readonly EscapeRung[] | (() => readonly EscapeRung[]),
  options: EscapeLadderOptions = {},
): EscapeLadder {
  const ran = new State<string | undefined>(undefined);
  const said = new State('');
  const list = typeof rungs === 'function' ? rungs : () => rungs;
  const first = () => list().find((r) => r.active());
  const run = (rung: EscapeRung, e: KeyboardEvent) => {
    e.preventDefault();
    rung.run();
    ran.set(rung.id);
    const text = rung.title ?? rung.id;
    said.set(said.value === text ? `${text} ` : text);
    return true;
  };
  const handle = (e: KeyboardEvent): boolean => {
    if (!free(e)) return false;
    const rung = first();
    return rung ? run(rung, e) : false;
  };
  const onRoot = (e: Event) => void handle(e as KeyboardEvent);
  root.addEventListener('keydown', onRoot);
  const doc = root.ownerDocument;
  const onDoc = (e: Event) => {
    const k = e as KeyboardEvent;
    if (!free(k) || !doc || !unfocusedTarget(k.target, doc) || !options.unfocused?.(k)) return;
    const rung = first();
    if (rung?.unfocused) run(rung, k);
  };
  if (options.unfocused && doc) doc.addEventListener('keydown', onDoc);
  return {
    ran: ran.asReadonly,
    say: said.asReadonly,
    handle,
    dispose() {
      root.removeEventListener('keydown', onRoot);
      doc?.removeEventListener('keydown', onDoc);
    },
  };
}

/** The key went to nothing focused: the page's body, its root element or the document. */
function unfocusedTarget(t: EventTarget | null, doc: EventTarget & Partial<Document>): boolean {
  return t === doc || t === doc.body || t === doc.documentElement;
}
