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
   * Heard with the focus on nothing too (shell §4): an Escape while the page's body has the focus, in the ladder the
   * person last used (its `unfocused`). Why: a control removed under the focus leaves it on the body, and what is over
   * the content must still go on Escape.
   */
  readonly unfocused?: boolean;
  active(): boolean;
  run(): void;
}

/** How the ladder listens: `on` (`dom/scoped.ts`) in a view, so a paused scope hears nothing; default `addEventListener`. */
export type EscapeListen = (
  target: EventTarget,
  type: string,
  fn: (e: Event) => void,
  options?: AddEventListenerOptions,
) => () => void;

export interface EscapeLadderOptions {
  /**
   * Hear an Escape with the focus on nothing (the target the page's body; only its `unfocused` rungs) when this ladder's
   * root is the one the person last used: the last press or focus on the page was inside it, and nothing outside every
   * such root was pressed or focused since (a press or focus on the host page clears it). Why: only the UI the person
   * is in takes a key no element has; a host page's Escape is never a shell's. `leaves`: a selector inside the root where
   * a press or a focus gives the body's keys away (the stage's canvas: its app reads them, a tool's Escape first).
   */
  unfocused?: boolean | { readonly leaves?: string };
  listen?: EscapeListen;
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
type Doc = EventTarget & Partial<Document>;

const plainListen: EscapeListen = (target, type, fn, options) => {
  target.addEventListener(type, fn, options);
  return () => target.removeEventListener(type, fn, options);
};

/** The roots whose ladders hear the body's Escape, with where a press inside gives it away. */
const roots = new Map<unknown, string | undefined>();
/** The root the person last used (a press or a focus inside it), if nothing outside every root came since. */
let lastUsed: unknown;
/** The documents tracked, by how many roots in them. */
const tracked = new Map<Doc, number>();

/**
 * A press or a focus: the innermost registered root on its path (none on the host page, or a press or a focus where it
 * leaves).
 */
function track(e: Event): void {
  const path = typeof e.composedPath === 'function' ? e.composedPath() : [];
  const at = path.findIndex((n) => roots.has(n));
  const owner = at < 0 ? undefined : path[at];
  const leaves = owner === undefined ? undefined : roots.get(owner);
  // a press where it leaves, or the focus put there (a press on a named canvas focuses it: stage §2)
  if (leaves)
    for (let i = 0; i < at; i++) {
      const n = path[i] as { matches?(selector: string): boolean };
      if (typeof n.matches === 'function' && n.matches(leaves)) return void (lastUsed = undefined);
    }
  lastUsed = owner;
}

function watchUse(root: Target, doc: Doc, leaves: string | undefined): () => void {
  roots.set(root, leaves);
  const n = tracked.get(doc) ?? 0;
  tracked.set(doc, n + 1);
  if (n === 0) {
    doc.addEventListener('pointerdown', track, true);
    doc.addEventListener('focusin', track, true);
  }
  return () => {
    roots.delete(root);
    if (lastUsed === root) lastUsed = undefined;
    const k = (tracked.get(doc) ?? 1) - 1;
    if (k > 0) return void tracked.set(doc, k);
    tracked.delete(doc);
    doc.removeEventListener('pointerdown', track, true);
    doc.removeEventListener('focusin', track, true);
  };
}

/**
 * The app's Escape ladder over `root` (shell §4): its keydowns' Escape, after the dismissal rule and a field's own, runs
 * the first active rung and stops; none active, nothing (the key goes on). `rungs` may be a getter (an order that
 * follows the app). With `unfocused`, an Escape with the focus on nothing runs the first active rung if it is
 * `unfocused` and this root was the one last used; heard at the window, after every listener of the document (an app's
 * own order there goes first).
 */
export function escapeLadder(
  root: Target,
  rungs: readonly EscapeRung[] | (() => readonly EscapeRung[]),
  options: EscapeLadderOptions = {},
): EscapeLadder {
  const listen = options.listen ?? plainListen;
  const ran = new State<string | undefined>(undefined);
  const said = new State('');
  const list = typeof rungs === 'function' ? rungs : () => rungs;
  const first = () => list().find((r) => r.active());
  const run = (rung: EscapeRung, e: KeyboardEvent) => {
    e.preventDefault();
    rung.run();
    ran.set(rung.id);
    const text = rung.title ?? rung.id;
    said.set(said.value === text ? `${text}\u00a0` : text);
    return true;
  };
  const handle = (e: KeyboardEvent): boolean => {
    if (!free(e)) return false;
    const rung = first();
    return rung ? run(rung, e) : false;
  };
  const offs = [listen(root, 'keydown', (e) => void handle(e as KeyboardEvent))];
  const doc = root.ownerDocument;
  const win = doc?.defaultView;
  if (options.unfocused && doc && win) {
    offs.push(watchUse(root, doc, typeof options.unfocused === 'object' ? options.unfocused.leaves : undefined));
    offs.push(
      listen(win, 'keydown', (e) => {
        const k = e as KeyboardEvent;
        if (lastUsed !== root || !free(k) || !unfocusedTarget(k.target, doc)) return;
        const rung = first();
        if (rung?.unfocused) run(rung, k);
      }),
    );
  }
  return {
    ran: ran.asReadonly,
    say: said.asReadonly,
    handle,
    dispose() {
      for (const off of offs.splice(0)) off();
    },
  };
}

/** The key went to nothing focused: the page's body, its root element or the document. */
function unfocusedTarget(t: EventTarget | null, doc: Doc): boolean {
  return t === doc || t === doc.body || t === doc.documentElement;
}
