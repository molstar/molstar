/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Whose the images of the canvas are (`_spec/security.md`, Security › The canvas's images): no cell reads them, and the
// canvas reads one at its next draw or long after the run that named it. So every address has an owner, kept by the
// background that names it, by its own object: what the history gives back is that object, what a file says is another.

import type { PluginState } from '@molstar/engine/state';
import type { ReadScope } from './policy.js';

const FileScope: ReadScope = { origin: 'file' };
const isTrusted = ({ origin }: ReadScope) => origin === 'person' || origin === 'host';

/** Who named each address. */
type Owners = ReadonlyMap<string, ReadScope>;
/** Of all the addresses, or of each. */
export type ImageOwner = ReadScope | Owners;
const None: Owners = new Map();
const ownerIn = (by: ImageOwner | undefined, url: string) => (by && 'origin' in by ? by : by?.get(url));

/** The addresses a background (a style, an engine variant) names; a file somebody picked is none. */
function addressesOf(value: unknown, out = new Set<string>()): Set<string> {
  if (typeof value === 'string') out.add(value);
  else if (value && typeof value === 'object') {
    const { kind, url } = value as { kind?: unknown; url?: unknown };
    if (kind === 'url') addressesOf(url, out);
    else if (kind !== 'file') for (const v of Object.values(value)) addressesOf(v, out);
  }
  return out;
}
/** Of its `source`, its `faces`: a choice's `name` is none. */
const imagesOf = (background: object | undefined) => {
  type Choice = { params?: unknown } | undefined;
  const { params } = (background ?? {}) as { params?: { source?: Choice; faces?: Choice } };
  return addressesOf([params?.source?.params, params?.faces?.params]);
};

/** The key a snapshot step keeps the looks under. */
export const LookStateKey = 'struct:canvas-look';

type CanvasOf = { readonly props?: unknown } | undefined;
/** The background engine props name. */
export const backgroundOf = (canvas: CanvasOf) =>
  (canvas?.props as { postprocessing?: { background?: { variant?: object } } } | undefined)?.postprocessing?.background
    ?.variant;

/** Every background a step holds: its canvas's, its frames', its looks'. */
export function backgroundsOf(snapshot: PluginState.Snapshot): object[] {
  const looks = snapshot.custom?.[LookStateKey] as Record<string, { background?: { style?: object } }> | undefined;
  return [
    backgroundOf(snapshot.canvas3d),
    ...(snapshot.transition?.frames.map((f) => backgroundOf(f.canvas3d)) ?? []),
    ...Object.values(looks ?? {}).map((look) => look?.background?.style),
  ].filter((b): b is object => !!b && typeof b === 'object');
}

export class CanvasOwner {
  readonly #of = new WeakMap<object, Owners>();
  #shown = None;
  #writing: ImageOwner | undefined;

  /** `run`: the scope of the command that runs now. */
  constructor(private readonly run: () => ReadScope | undefined) {}

  /** Who names what the running command names. */
  get writer(): ReadScope {
    return this.run() ?? FileScope;
  }

  /** Who names what no command does (a step, a frame, a session's look): the file being opened, else a file. */
  get brought(): ReadScope {
    const run = this.run();
    return run?.origin === 'file' ? run : FileScope;
  }

  /** Who named the images shown now. */
  get shown(): ImageOwner {
    return this.#shown;
  }

  /** Who named those of `background`, where that is known. */
  ownersOf(background: object | undefined): ImageOwner | undefined {
    return background && this.#of.get(background);
  }

  /** `background` is held by something shown later: its images are `by`'s, unless they are known to be somebody's. */
  keep(background: object, by: ImageOwner): void {
    if (!this.#of.has(background)) this.#of.set(background, this.#owners(background, by));
  }

  /**
   * A command makes `next` of `now`, naming `named`. Of an address `now` has, a person or the host becomes the owner by
   * naming it, nobody by leaving it; so of an address of `from`, what the gesture began with. Whether one changed
   * hands: it is to be read again.
   */
  edit(next: object, now: object, named: unknown, from: object = now): boolean {
    const { writer } = this;
    const says = addressesOf(named);
    const had = new Map([...(this.#of.get(from) ?? None), ...(this.#of.get(now) ?? None)]);
    let isTaken = false;
    const owners = new Map<string, ReadScope>();
    for (const url of imagesOf(next)) {
      const before = had.get(url);
      const takes = !before || (says.has(url) && isTrusted(writer) && !isTrusted(before));
      if (before && takes) isTaken = true;
      owners.set(url, !takes ? before : says.has(url) ? writer : FileScope);
    }
    this.#of.set(next, owners);
    return isTaken;
  }

  /** `write`, at once, a value that was kept: its images are read as `by` (undefined: a file). */
  as<T>(by: ImageOwner | undefined, write: () => T): T {
    const before = this.#writing;
    this.#writing = by ?? FileScope;
    try {
      return write();
    } finally {
      this.#writing = before;
    }
  }

  /**
   * The canvas shows `background` from now on. Each image is whose it is known to be, else `by`'s; without one, whose
   * it was as the canvas showed it already, else brought.
   */
  show(background: object, by?: ImageOwner): void {
    this.keep(background, this.#owners(background, by ?? this.#writing, this.#shown));
    this.#shown = this.#of.get(background)!;
  }

  /** Whom the canvas reads `url` as: never whose command happens to run. */
  readerOf(url: string): ReadScope {
    const known = this.#shown.get(url);
    if (known) return known;
    const by = ownerIn(this.#writing, url);
    // (where no look follows the canvas)
    if (by) this.#shown = new Map([...this.#shown, [url, by]]);
    return by ?? this.brought;
  }

  #owners(background: object, ...by: readonly (ImageOwner | undefined)[]): Owners {
    const owners = new Map<string, ReadScope>();
    for (const url of imagesOf(background)) {
      let owner: ReadScope | undefined;
      for (const b of by) owner ??= ownerIn(b, url);
      owners.set(url, owner ?? this.brought);
    }
    return owners;
  }
}
