/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The pictures of the descriptions shown (viewer › Markdown): read as they come near the view, a few at a time, held
// within `config.markdown.images` for each text and for all of them, let go of with their text.

import { fileToDataUri } from '@molstar/core/util/file';
import type { MarkdownImage } from '@molstar/ui/components/markdown/markdown';
import { getScope } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { DescribedImagesBound } from '@molstar/struct-plugin/config';

/** The pictures read at once: each may be as large as one may be before it is known to be. */
const MaxReads = 4;
/** How long one holds up the others (ms): a server that never answers keeps its read, not its place. */
export const ReadTurn = 3000;

/** What is held: of one text, or of all. */
class Held {
  count = 0;
  bytes = 0;
  pixels = 0;
  constructor(readonly max: DescribedImagesBound) {}

  /** Whether one more is within the bound. */
  fits(bytes = 0, pixels = 0) {
    const { max } = this;
    return this.count < max.count && this.bytes + bytes <= max.bytes && this.pixels + pixels <= max.pixels;
  }

  add(sign: 1 | -1, bytes: number, pixels: number) {
    this.count += sign;
    this.bytes += sign * bytes;
    this.pixels += sign * pixels;
  }
}

/** All texts of one plugin: what they hold, and the reads that wait for their turn. */
interface Page {
  readonly held: Held;
  reading: number;
  readonly waiting: (() => void)[];
}
const Pages = new WeakMap<StructPlugin, Page>();

function pageOf(plugin: StructPlugin): Page {
  let page = Pages.get(plugin);
  if (!page)
    Pages.set(plugin, (page = { held: new Held(plugin.config.markdown.images.perPage), reading: 0, waiting: [] }));
  return page;
}

/** Runs `f` once fewer than `MaxReads` do, those over `ReadTurn` not counted. */
async function inTurn<T>(page: Page, f: () => Promise<T>): Promise<T> {
  if (page.reading >= MaxReads) await new Promise<void>((r) => page.waiting.push(r));
  else page.reading++;
  let isDone = false;
  // (its place goes to the next one waiting)
  const leave = () => {
    if (isDone) return;
    isDone = true;
    clearTimeout(turn);
    const next = page.waiting.shift();
    if (next) next();
    else page.reading--;
  };
  const turn = setTimeout(leave, ReadTurn);
  try {
    return await f();
  } finally {
    leave();
  }
}

/** One text's pictures, each address read once. */
class TextPictures {
  readonly #held: Held;
  readonly #made = new Map<string, Promise<string>>();
  readonly #stop = new AbortController();
  /** What is undone as the text goes. */
  readonly #undo: (() => void)[] = [];

  constructor(
    private readonly plugin: StructPlugin,
    private readonly page: Page,
  ) {
    this.#held = new Held(plugin.config.markdown.images.perText);
  }

  dispose() {
    this.#stop.abort();
    for (const f of this.#undo.splice(0)) f();
    this.#made.clear();
  }

  read(src: string, isPolicy: boolean): Promise<string> {
    const known = this.#made.get(src);
    if (known) return known;
    const url = inTurn(this.page, () => this.#read(src, isPolicy));
    this.#made.set(src, url);
    // (one that failed is asked again the next time it is drawn)
    url.catch(() => this.#made.delete(src));
    return url;
  }

  async #read(src: string, isPolicy: boolean): Promise<string> {
    const { signal } = this.#stop;
    signal.throwIfAborted();
    this.#check();
    const read = this.plugin.models.snapshots.picture(src, { held: !isPolicy, signal });
    if (!read) throw new Error('It is not there any more');
    const { blob, pixels } = await read;
    signal.throwIfAborted();
    this.#hold(blob.size, pixels);
    // a drawing by an address without an origin: opened in a tab of its own, its script would else run as the page's
    if (blob.type === 'image/svg+xml') return fileToDataUri(new File([blob], 'drawing.svg', { type: blob.type }));
    const url = URL.createObjectURL(blob);
    this.#undo.push(() => URL.revokeObjectURL(url));
    return url;
  }

  #hold(bytes: number, pixels: number) {
    this.#check(bytes, pixels);
    for (const held of [this.#held, this.page.held]) {
      held.add(1, bytes, pixels);
      this.#undo.push(() => held.add(-1, bytes, pixels));
    }
  }

  #check(bytes?: number, pixels?: number) {
    if (this.#held.fits(bytes, pixels) && this.page.held.fits(bytes, pixels)) return;
    throw new Error('More pictures than this viewer shows at once');
  }
}

/**
 * The pictures of the texts a host draws, by their address: one to read as it comes near the view, or undefined, the
 * renderer's own way with it. `isPolicy`: those on the web too, as the read policy lets a file read.
 */
export function describedPictures(plugin: StructPlugin, isPolicy: boolean): (src: string) => MarkdownImage | undefined {
  // a text is what its scope draws: a step's goes as the next one's is drawn
  const texts = new WeakMap<object, TextPictures>();
  const own = getScope();
  return (src) => {
    // (nothing is read by asking: whether the plugin has it, or may read it)
    if (!isPolicy && !plugin.models.snapshots.hasPicture(src)) return undefined;
    const scope = getScope() ?? own;
    let text = scope && texts.get(scope);
    if (!text) {
      const made = new TextPictures(plugin, pageOf(plugin));
      text = made;
      if (scope) {
        texts.set(scope, made);
        scope.onCleanup(() => made.dispose());
      }
    }
    return { read: () => text.read(src, isPolicy) };
  };
}
