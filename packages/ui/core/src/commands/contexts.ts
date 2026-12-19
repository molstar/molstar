/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Key contexts (commands §6.2): names the app turns on and off; a command's `context` makes its key work only while its
// context is active, the last entered first. DOM-free.

import { type ReadonlyState, State } from '@molstar/core/reactive';

/** A context as Help names it (commands §6.6): its title, and what says when it is on. */
export interface KeyContext {
  readonly id: string;
  readonly title: string;
  /** When it is on ("While a take is being made"): Help's caption. */
  readonly caption?: string;
}

const None: readonly string[] = [];

/** The active key contexts of a command manager (`manager.contexts`). */
export class KeyContexts {
  readonly #active = new State<readonly string[]>(None);
  readonly #registered = new State<readonly KeyContext[]>([]);
  /** How many times each active context was entered and not yet left. */
  readonly #counts = new Map<string, number>();

  /** The active contexts, the last entered first; a new list on each change. */
  get active(): ReadonlyState<readonly string[]> {
    return this.#active.asReadonly;
  }

  /** The contexts the app named for Help (`register`), in order. */
  get registered(): ReadonlyState<readonly KeyContext[]> {
    return this.#registered.asReadonly;
  }

  /**
   * Turns a context on; the returned function leaves it. Entered again while active it stays where it is and is active
   * once, until its last leave. Why counted: two parts of an app may enter one context, and one leaving must not end
   * it for the other.
   */
  enter(id: string): () => void {
    const n = this.#counts.get(id) ?? 0;
    this.#counts.set(id, n + 1);
    if (n === 0) this.#active.set([id, ...this.#active.value]);
    let left = false;
    return () => {
      if (left) return;
      left = true;
      const k = (this.#counts.get(id) ?? 1) - 1;
      if (k > 0) {
        this.#counts.set(id, k);
        return;
      }
      this.#counts.delete(id);
      this.#active.set(this.#active.value.filter((c) => c !== id));
    };
  }

  /** Is the context active? */
  isActive(id: string): boolean {
    return this.#counts.has(id);
  }

  /** Names contexts for Help (their titles and captions); the returned function takes them away. */
  register(contexts: readonly KeyContext[]): () => void {
    this.#registered.set([...this.#registered.value.filter((c) => !contexts.some((x) => x.id === c.id)), ...contexts]);
    return () => this.#registered.set(this.#registered.value.filter((c) => !contexts.includes(c)));
  }

  /** The context's title: the app's (`register`), else its id. */
  contextTitle(id: string): string {
    return this.#registered.value.find((c) => c.id === id)?.title ?? id;
  }
}
