/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, listen, type ReadonlyState, State } from '@molstar/core/reactive';
import { findView } from './layout.js';
import type { ShellModel } from './shell-model.js';

/**
 * What the app keeps a pane (shell §2.1, app side): its stage's model, a plugin, whatever shared chrome acts on. Keyed
 * by pane id (the shell's: `content` or a view's ref); `active` is the active pane's entry, from any state of the
 * active pane's id (the shell's `activePane`). The shell never sees it: the layout says which pane, the app knows what
 * it holds. DOM-free.
 */
export class PaneMap<T> {
  readonly #entries = new State<ReadonlyMap<string, T>>(new Map());
  /** The active pane and its entry, or undefined when the app keeps nothing for it. */
  readonly active: ReadonlyState<{ readonly pane: string; readonly value: T } | undefined>;

  constructor(activePane: ReadonlyState<string>) {
    this.active = derive(
      [activePane, this.#entries],
      (pane, m) => (m.has(pane) ? { pane, value: m.get(pane)! } : undefined),
      (a, b) => a === b || (!!a && !!b && a.pane === b.pane && a.value === b.value),
    );
  }

  /** Keeps `value` for `pane`; returns the undo (the last set wins; the undo takes only its own back). */
  set(pane: string, value: T): () => void {
    const map = new Map(this.#entries.value);
    map.set(pane, value);
    this.#entries.set(map);
    return () => {
      if (this.#entries.value.get(pane) !== value) return;
      const next = new Map(this.#entries.value);
      next.delete(pane);
      this.#entries.set(next);
    };
  }

  get(pane: string): T | undefined {
    return this.#entries.value.get(pane);
  }
}

/** The links each shell draws (its marks, its pane menu's Link and Unlink): the app's `PaneLinks` made with it. */
const shellLinks = new WeakMap<ShellModel, State<PaneLinks | undefined>>();

/** The `PaneLinks` made for a shell (`new PaneLinks(shell)`) as a state: made after the shell's view, it is followed. */
export function linksState(shell: ShellModel): ReadonlyState<PaneLinks | undefined> {
  let s = shellLinks.get(shell);
  if (!s) shellLinks.set(shell, (s = new State<PaneLinks | undefined>(undefined)));
  return s.asReadonly;
}

/** The `PaneLinks` made for a shell, if any: its marks and menu rows read it. */
export function linksOf(shell: ShellModel): PaneLinks | undefined {
  return shellLinks.get(shell)?.value;
}

/**
 * Linked panes (shell §2.1, app side, DOM-free): sets of pane ids (`content` or a view's ref) the app keeps in step; what
 * is kept in step (a camera, a selection, a range) is the app's. Made with a shell, the shell draws a link mark on each
 * linked pane and offers Link and Unlink in its pane menu, and a pane closed leaves its links. Why: the shell knows panes, not what they show.
 */
export class PaneLinks {
  readonly #sets = new State<readonly ReadonlySet<string>[]>([]);

  constructor(shell?: ShellModel) {
    if (!shell) return;
    linksState(shell);
    shellLinks.get(shell)!.set(this);
    // a pane closed (hidden in its place, or out of the layout) leaves its links; the view over the content keeps them
    listen(shell.layout, () => {
      const l = shell.layout.value;
      const gone = (p: string) =>
        p !== 'content' && shell.placements.over.value !== p && (!findView(l, p) || l.hidden.includes(p));
      for (const set of this.#sets.value) for (const p of set) if (gone(p)) this.unlink(p);
    });
  }

  /** The sets of linked panes (each of two or more), a new value at each change. */
  get sets(): ReadonlyState<readonly ReadonlySet<string>[]> {
    return this.#sets.asReadonly;
  }

  /** Links `a` and `b`: their sets become one (a pane is in one set at most). */
  link(a: string, b: string): void {
    if (a === b) return;
    const sets = this.#sets.value;
    const sa = sets.find((x) => x.has(a));
    const sb = sets.find((x) => x.has(b));
    if (sa && sa === sb) return;
    const merged = new Set([...(sa ?? [a]), ...(sb ?? [b])]);
    this.#sets.set([...sets.filter((x) => x !== sa && x !== sb), merged]);
  }

  /** Takes `pane` out of its set (a set left with one pane goes). */
  unlink(pane: string): void {
    const sets = this.#sets.value;
    const at = sets.find((x) => x.has(pane));
    if (!at) return;
    const rest = new Set([...at].filter((p) => p !== pane));
    this.#sets.set([...sets.filter((x) => x !== at), ...(rest.size > 1 ? [rest] : [])]);
  }

  /** The panes linked with `pane` (itself left out); none when it is not linked. */
  linked(pane: string): readonly string[] {
    const at = this.#sets.value.find((x) => x.has(pane));
    return at ? [...at].filter((p) => p !== pane) : [];
  }
}
