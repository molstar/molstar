/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A text's camera (_spec §12, The camera): a value, made by its loads and its camera commands with no canvas and no
// frame. Each is an aim: its key is what it comes to (the atoms, not their name; the turn), its view where that puts
// the camera. A view is given to the canvas once, at the end, and only where the aims are not those it was given for.

import type { View } from './views.js';

/** What a load or a camera command came to. */
export interface Aim {
  readonly key: string;
  readonly view: View;
  /** Whether a command said it (a load frames only what no command did). */
  readonly isSaid: boolean;
  /** Whether the canvas glides there, where it is the last. */
  readonly glides?: boolean;
}

/** The aims the canvas was given last. */
export type GivenAims = readonly Aim[];

export class Aims {
  readonly #met: Aim[];
  #isSame = true;

  constructor(
    /** Where the text began. */
    private readonly start: View,
    /** Those of the commands that ran before this run. */
    before: readonly Aim[],
    /** Those the canvas was given; none: whatever these are is given it. */
    private readonly given: GivenAims | undefined,
    /** The projection, by which a view is framed. */
    private readonly lens: () => string,
  ) {
    this.#met = [];
    for (const aim of before) this.#add(aim.key, () => aim);
  }

  get all(): readonly Aim[] {
    return [...this.#met];
  }

  /** The text's camera so far. */
  get view(): View {
    return this.#met.at(-1)?.view ?? this.start;
  }

  get isSaid(): boolean {
    return this.#met.some((a) => a.isSaid);
  }

  /** Whether the canvas has these: its camera is where they put it, or where a person turned it since. */
  get isGiven(): boolean {
    return this.#isSame && this.given?.length === this.#met.length;
  }

  /** The key a command's aim has now, and whether the canvas was given that one next. */
  next(to: unknown): { readonly key: string; readonly isGiven: boolean } {
    const key = `${JSON.stringify(to)} ${this.lens()}`;
    return { key, isGiven: this.#isSame && this.given?.[this.#met.length]?.key === key };
  }

  /** A camera command: `to` is what it comes to, `go` the view it makes of the one before. */
  turn(to: unknown, go: (view: View) => View, glides = false): void {
    this.#add(this.next(to).key, () => ({ view: go(this.view), isSaid: true, glides }));
  }

  /** A load: it frames everything there is, until a command says the view. */
  load(to: unknown, frame: (view: View) => View): void {
    this.#add(JSON.stringify(to), () => ({ view: this.isSaid ? this.view : frame(this.view), isSaid: false }));
  }

  /** The same aim keeps its view: where it began and what it comes to are the same. */
  #add(key: string, make: () => Omit<Aim, 'key'>): void {
    const was = this.given?.[this.#met.length];
    this.#isSame &&= was?.key === key;
    this.#met.push(this.#isSame ? was! : { ...make(), key });
  }
}
