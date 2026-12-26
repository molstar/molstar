/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { LoadOnce } from '@molstar/ui/load-once';
import type { Lens, Lenses, LensPlace } from './lens.js';
import type { LensDom, LensSpots } from './lens-dom.js';
import type { SeqViewer } from './viewer.js';

// The ready places of a lens (_spec/composition.md "Hover card", A lens): at the pointer, in the hover card's surface, or
// in an element of the page; a pin a popover of its own by either, unless the application has an element for pins.
// Their DOM (`lens-dom.tsx`) is a lazy chunk, loaded by the first lens that shows.

const Dom = new LoadOnce(() => import('./lens-dom.js'));
/** @internal The places' chunk, landed (a test awaits it). */
export const loadLensDom = () => Dom.load();

export interface LensPlaceOptions {
  /** An element of the page the pins go in, one under another; absent: each a popover where it was pinned. */
  readonly pinsIn?: HTMLElement;
}

/** At the pointer: it never takes it; a pin does, is moved by its line and closed. */
export function lensPopover(options: LensPlaceOptions = {}): LensPlace {
  return new Place('pointer', undefined, options.pinsIn);
}

/** In an element of the page, always there: its width is the element's, its surface and its corners too. */
export function lensIn(element: HTMLElement, options: LensPlaceOptions = {}): LensPlace {
  return new Place('page', element, options.pinsIn);
}

class Place implements LensPlace {
  readonly pins: 'pointer' | 'page';
  private _lenses: Lenses | undefined;
  private _first: SeqViewer | undefined;
  private readonly _mounted = new Set<Lens>();
  /** Where the pins were put, kept while the first viewer's canvas is mounted anew. */
  private readonly _spots: LensSpots = new WeakMap();
  private _dom: LensDom | undefined;

  constructor(
    readonly kind: 'pointer' | 'page',
    private readonly _in: HTMLElement | undefined,
    private readonly _pinsIn: HTMLElement | undefined,
  ) {
    this.pins = _pinsIn ? 'page' : 'pointer';
  }

  attach(lenses: Lenses, first: SeqViewer): () => void {
    if (this._lenses) throw new Error('A lens place is one createLenses’ own: make another');
    this._lenses = lenses;
    this._first = first;
    const off = first.element.listen(() => {
      this._end();
      this._start();
    });
    return () => {
      off();
      this._end();
      this._mounted.clear();
      this._lenses = this._first = undefined;
    };
  }

  mount(lens: Lens): () => void {
    this._mounted.add(lens);
    if (this._dom) this._dom.add(lens);
    else this._start();
    return () => {
      this._mounted.delete(lens);
      this._dom?.remove(lens);
    };
  }

  private _start(): void {
    const container = this._first?.element.value;
    // headless, or its canvas not mounted yet: the lenses are whole without it
    if (!container || !this._mounted.size) return;
    const make = (m: { LensDom: typeof LensDom }) => {
      if (this._dom || !this._lenses || this._first?.element.value !== container) return;
      this._dom = new m.LensDom(this._lenses, this._first, container, this._spots, this._in, this._pinsIn);
      for (const lens of this._mounted) this._dom.add(lens);
    };
    if (Dom.value) make(Dom.value);
    // a load that failed is tried again by the next lens that shows
    else void Dom.load().then(make, () => undefined);
  }

  private _end(): void {
    this._dom?.dispose();
    this._dom = undefined;
  }
}
