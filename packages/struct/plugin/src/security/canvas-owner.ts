/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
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

/** What of a canvas names images, each by its own object: its background, and what lights the scene. */
export interface CanvasImages {
  /** A style, an engine variant. */
  readonly background?: object;
  /** An environment (`renderer.environment`): an image; of the skybox shown, they are the background's. */
  readonly light?: object;
}
type Place = keyof CanvasImages;
const Places: readonly Place[] = ['background', 'light'];
/** Whose those of each are. */
export type CanvasImageOwners = Partial<Record<Place, ImageOwner>>;
const None: Owners = new Map();
const ownerIn = (by: ImageOwner | undefined, url: string) => (by && 'origin' in by ? by : by?.get(url));

/** The addresses a value names; a file somebody picked is none. */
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
const imagesOf = (value: object | undefined) => {
  type Choice = { params?: unknown } | undefined;
  const { params } = (value ?? {}) as { params?: { source?: Choice; faces?: Choice } };
  return addressesOf([params?.source?.params, params?.faces?.params]);
};

/** The key a snapshot step keeps the looks under. */
export const LookStateKey = 'struct:canvas-look';

type CanvasOf = { readonly props?: unknown } | undefined;
const objectOf = (v: unknown) => (v && typeof v === 'object' ? v : undefined);

/** What of engine props names images, as far as they say it. */
export function canvasImages(canvas: CanvasOf): CanvasImages {
  type Props = { postprocessing?: { background?: { variant?: unknown } }; renderer?: { environment?: unknown } };
  const { postprocessing, renderer } = (canvas?.props ?? {}) as Props;
  return { background: objectOf(postprocessing?.background?.variant), light: objectOf(renderer?.environment) };
}

/** What of a look, or of a patch of one, does. */
export function lookImages(look: unknown): CanvasImages {
  type Look = { background?: { style?: unknown }; lighting?: { params?: { environment?: unknown } } };
  const { background, lighting } = (look ?? {}) as Look;
  return { background: objectOf(background?.style), light: objectOf(lighting?.params?.environment) };
}

/** All that a step holds: its canvas's, its frames', its looks'. */
export function stepImages(snapshot: PluginState.Snapshot): CanvasImages[] {
  const looks = snapshot.custom?.[LookStateKey] as Record<string, unknown> | undefined;
  return [
    canvasImages(snapshot.canvas3d),
    ...(snapshot.transition?.frames.map((f) => canvasImages(f.canvas3d)) ?? []),
    ...Object.values(looks ?? {}).map(lookImages),
  ];
}

export class CanvasOwner {
  readonly #of = new WeakMap<object, Owners>();
  readonly #shown: Record<Place, Owners> = { background: None, light: None };
  /** Of what is written now, a background (`as`): whose, and the addresses it names. */
  #writing: { readonly by: ImageOwner; readonly urls: ReadonlySet<string> } | undefined;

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

  /** Who named the images of the background shown now. */
  get shown(): ImageOwner {
    return this.#shown.background;
  }

  /**
   * Who named what `images` has: a file, where that is not known. `none`: whose what it does not have is (the
   * defaults', where it is laid over them), without it as it was.
   */
  ownersOf(images: CanvasImages, none?: ReadScope): CanvasImageOwners {
    const out: CanvasImageOwners = {};
    for (const place of Places) {
      const value = images[place];
      const by = value ? (this.#of.get(value) ?? this.brought) : none;
      if (by) out[place] = by;
    }
    return out;
  }

  /** `images` are held by something shown later: they are `by`'s, unless they are known to be somebody's. */
  keep(images: CanvasImages, by: ImageOwner): void {
    for (const place of Places) {
      const value = images[place];
      if (value) this.#keep(value, by);
    }
  }

  #keep(value: object, ...by: readonly (ImageOwner | undefined)[]) {
    if (!this.#of.has(value)) this.#of.set(value, this.#owners(value, ...by));
  }

  /** `edit` of each of `next` that is another than in `now`: whether an image of one is to be read again. */
  editAll(next: CanvasImages, now: CanvasImages, named: Partial<Record<Place, unknown>>, from?: CanvasImages): boolean {
    let isTaken = false;
    for (const place of Places) {
      const [a, b] = [next[place], now[place]];
      if (a && a !== b && this.#edit(a, b ?? {}, named[place], from?.[place])) isTaken = true;
    }
    return isTaken;
  }

  /**
   * A command makes `next` of `now`, naming `named`. Of an address `now` has, a person or the host becomes the owner by
   * naming it, nobody by leaving it; so of an address of `from`, what the gesture began with. Whether one changed
   * hands: it is to be read again.
   */
  #edit(next: object, now: object, named: unknown, from: object = now): boolean {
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

  /** `write`, at once, a `background` that was kept: its images, no others, are read as `by` (undefined: a file). */
  as<T>(by: ImageOwner | undefined, write: () => T, background: unknown): T {
    const before = this.#writing;
    const { variant } = (background ?? {}) as { variant?: unknown };
    this.#writing = { by: by ?? FileScope, urls: imagesOf(objectOf(variant)) };
    try {
      return write();
    } finally {
      this.#writing = before;
    }
  }

  /**
   * The canvas shows `images` from now on, what they do not have as before. Each is whose it is known to be, else
   * `by`'s; without one, whose it was as the canvas showed it there already, else brought.
   */
  show(images: CanvasImages, by?: CanvasImageOwners): void {
    for (const place of Places) {
      const value = images[place];
      if (!value) continue;
      this.#keep(value, by?.[place] ?? (place === 'background' ? this.#writing?.by : undefined), this.#shown[place]);
      this.#shown[place] = this.#of.get(value)!;
    }
  }

  /**
   * `images` are the canvas's own objects of what it shows: a step made of its props has them (a MolViewSpec's leaves
   * the light as it is), and is no other's for it. Whose they were before does not count: the canvas keeps its object
   * where it is given an equal one, which may be another's.
   */
  drawn(images: CanvasImages): void {
    for (const place of Places) {
      const value = images[place];
      if (value) this.#of.set(value, this.#owners(value, this.#shown[place]));
    }
  }

  /**
   * Whom the canvas reads `url` as: never whose command happens to run. Of one that both the background, shown or
   * written now, and the light name, the person or the host where either is theirs: they named it, and it is one image.
   */
  readerOf(url: string): ReadScope {
    const { background, light } = this.#shown;
    const writing = this.#writing;
    const [a, b] = [background.get(url), light.get(url)];
    const by = writing?.urls.has(url) ? ownerIn(writing.by, url) : undefined;
    // (where no look follows the canvas)
    if (by && (!a || isTrusted(by))) this.#shown.background = new Map([...background, [url, by]]);
    return [by, b, a].find((o) => o && isTrusted(o)) ?? a ?? b ?? by ?? this.brought;
  }

  #owners(value: object, ...by: readonly (ImageOwner | undefined)[]): Owners {
    const owners = new Map<string, ReadScope>();
    for (const url of imagesOf(value)) {
      let owner: ReadScope | undefined;
      for (const b of by) owner ??= ownerIn(b, url);
      owners.set(url, owner ?? this.brought);
    }
    return owners;
  }
}
