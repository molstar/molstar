/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The menu's one search box (commands §5.1), the list's and find's: its input (a combobox that keeps the focus), what
// is typed and what is searched, the highlight and its keys, what is said. Who lists says what it lists (`use`).

import { derive, KeyedSelector, type ReadonlyState } from '@molstar/core/reactive';
import {
  announce,
  effect,
  flushFrame,
  follow,
  frameState,
  onCleanup,
  requireScope,
  setAttr,
  uniqueId,
  watch,
} from '../../dom/index.js';
import { state } from '../../state.js';
import { classes } from './_generated/command-menu.module.css.js';

/** What the box is while something lists under it. */
export interface SearchUse {
  readonly label: string;
  readonly placeholder: ReadonlyState<string>;
  /** The id of what describes it, if anything does now. */
  readonly describedBy?: ReadonlyState<string | undefined>;
  /** The rows the arrows go through, by key, in order: the row highlighted by the person stays so as others come. */
  readonly picks?: ReadonlyState<readonly string[]>;
  /** The row highlighted before the person goes to one; -1 none. The first by default. */
  readonly start?: ReadonlyState<number>;
  /** What is said as it changes ("3 results"). */
  readonly said?: ReadonlyState<string>;
  /** A text typed, before it is the box's: where another list takes over, it finds the text in the box. */
  typed?(text: string): void;
  /** The text was typed or written: what was under way over the text before is left. */
  wrote?(): void;
  /** A key but the arrows, Enter and an IME's: true, it was its. */
  key?(e: KeyboardEvent): boolean;
  /** Enter, over the highlighted row, if there is one. */
  enter?(e: KeyboardEvent): void;
}

const NoPicks: readonly string[] = [];

export class SearchBox {
  readonly text = state('');
  /** What is searched: the typed text, once a frame (dom §3); the input shows each key. */
  readonly query = frameState('');
  /** The highlighted row, by its place among the rows that can be picked; -1 none. */
  readonly highlight = state(0);
  /** Whether the person moved through the rows (an arrow key, the pointer) since the text was typed. */
  readonly moved = state(false);
  readonly listId = uniqueId('msui-command-list');
  readonly input: HTMLInputElement;
  /** Told only to the rows a move of the highlight concerns. */
  readonly #highlighted = new KeyedSelector(this.highlight.asReadonly);
  #uses: SearchUse[] = [];
  #picks: readonly string[] = NoPicks;

  constructor(initial = '') {
    this.text.set(initial);
    this.query.set(initial);
    this.input = (
      <input
        class={classes.input}
        type="text"
        role="combobox"
        aria-expanded="true"
        aria-controls={this.listId}
        aria-autocomplete="list"
        autocomplete="off"
        spellcheck={false}
        onInput={(e) => {
          const text = e.currentTarget.value;
          this.#use?.typed?.(text);
          this.write(text);
        }}
        onKeyDown={(e) => this.#key(e)}
      />
    ) as HTMLInputElement;
    this.input.value = initial;
  }

  get #use(): SearchUse | undefined {
    return this.#uses[this.#uses.length - 1];
  }

  optionId(i: number): string {
    return `${this.listId}-${i}`;
  }

  /** Whether the row at `i` is the highlighted one. */
  isAt(i: number): ReadonlyState<boolean> {
    return this.#highlighted.key(i);
  }

  /** Moves the highlight, as an arrow key and the pointer do. */
  move(i: number): void {
    this.highlight.set(i);
    this.moved.set(true);
  }

  /** The text, as if it were typed; searched in the next frame, or at once with `now`. */
  write(text: string, now = false): void {
    this.#use?.wrote?.();
    this.text.set(text);
    if (this.input.value !== text) this.input.value = text;
    this.query.offer(text);
    if (now) this.settle();
    this.#restart();
  }

  #restart(): void {
    this.highlight.set(this.#use?.start?.value ?? 0);
    this.moved.set(false);
  }

  /** What is typed is searched now. */
  settle(): void {
    if (this.query.latest !== this.query.value) flushFrame();
  }

  /** What lists under the box from now on, until its scope ends (then what listed before, if it is still there). */
  use(what: SearchUse): void {
    const { input } = this;
    this.#uses.push(what);
    onCleanup(() => {
      this.#uses = this.#uses.filter((x) => x !== what);
    });
    const picks = what.picks ?? state(NoPicks);
    this.#picks = NoPicks;
    // another list, or rows that came late: the row the person went to stays highlighted wherever it is now
    effect(picks, (now) => {
      const was = this.moved.value ? this.#picks[this.highlight.value] : undefined;
      this.#picks = now;
      const at = was === undefined ? -1 : now.indexOf(was);
      if (at >= 0) this.highlight.set(at);
      else if (was !== undefined) {
        // gone: the first, not whichever took its place; the person has not gone to that one
        this.#restart();
      } else if (this.highlight.value >= now.length) this.#restart();
    });
    if (what.start) effect(what.start, () => !this.moved.value && this.#restart());
    const active = derive([this.highlight, picks], (h, p) => (p.length && h >= 0 ? this.optionId(h) : undefined));
    watch([active, what.placeholder, ...(what.describedBy ? [what.describedBy] : [])], () => {
      setAttr(input, 'aria-label', what.label);
      setAttr(input, 'aria-activedescendant', active.value);
      setAttr(input, 'placeholder', what.placeholder.value);
      setAttr(input, 'aria-describedby', what.describedBy?.value);
    });
    // by the announcer, from the box: heard inside the menu's modal (dom §7)
    const owner = requireScope('SearchBox');
    if (what.said) follow(what.said, (t, first) => (t || !first) && announce(t, { scope: owner, from: input }));
  }

  #key(e: KeyboardEvent): void {
    // an IME's keys compose the text: none is the list's
    if (e.isComposing || e.key === 'Process') return;
    this.settle();
    if (e.key === 'ArrowDown' || e.key === 'ArrowUp') {
      e.preventDefault();
      const n = this.#picks.length;
      const h = this.highlight.value;
      if (n) this.move(e.key === 'ArrowDown' ? (h + 1) % n : (h > 0 ? h : n) - 1);
    } else if (e.key === 'Enter') {
      e.preventDefault();
      this.#use?.enter?.(e);
    } else if (this.#use?.key?.(e)) e.preventDefault();
  }
}
