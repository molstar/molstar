/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The band's lens (viewer › Sequence, Lens): the residues at the pointer large enough to read, with what each track
// says there, at the pointer or in a row under the tracks (`sequence.set-lens`). Seq*'s lenses over the plugin's
// viewer; a hover and a click in one, a pinned one too, are the band's own to the 3D view. Part of the band's chunk.

import { derive } from '@molstar/core/reactive';
import {
  AddressingProvider,
  CursorProvider,
  HoverProvider,
  NavigateProvider,
  NavigatorProvider,
  SelectProvider,
} from '@molstar/seq-viewer/behaviors';
import { createLenses, type Lenses, type LensOptions } from '@molstar/seq-viewer/lens';
import { lensIn, lensPopover } from '@molstar/seq-viewer/lens-places';
import type { StructPlugin } from '@molstar/struct-plugin';
import { BandBindings, BandSelect } from '@molstar/struct-plugin/features/sequence/clicks';
import { bandLensShows } from './sequence-band.js';
import type {} from '@molstar/struct-plugin/default';

/** The column of what the tracks say: a number in both numberings in it ("103 author · 10 sequence"), px. */
const ValuesPx = 160;

const LensViewer: LensOptions['viewer'] = {
  behaviors: [
    { provider: HoverProvider },
    { provider: NavigateProvider },
    { provider: SelectProvider, params: BandSelect },
    { provider: CursorProvider },
    { provider: AddressingProvider },
    { provider: NavigatorProvider },
  ],
  bindings: BandBindings,
};

/**
 * The lenses of a mounted band, as `plugin.models.sequence.lens` says at each moment; another place makes them anew
 * (the pins close). `row`: the band's row under the tracks, shown while the lens is in it. Returns its end.
 */
export function bandLens(
  plugin: StructPlugin,
  viewer: Parameters<typeof createLenses>[0],
  row: { readonly element: HTMLElement; show(on: boolean): void },
): () => void {
  const seq = plugin.models.sequence;
  // lines of text are read as they are
  const shown = derive([seq.lens, seq.style], (l, style) => l.on && style === 'tracks');
  let lenses: Lenses | undefined;
  let place: string | undefined;
  const reads = bandLensShows(plugin);
  let offFollower = () => {};
  let offShown = () => {};
  let offHover = () => {};
  const unfollow = () => {
    offFollower();
    offShown();
    offHover();
    reads.set(false);
  };
  const follow = (made: Lenses) => {
    unfollow();
    const read = () => {
      offShown();
      const { shown } = made.follower.value;
      const tell = () => reads.set(!!shown.value);
      offShown = shown.listen(tell);
      tell();
    };
    // just pinned: what it read is in the pin, until the pointer moves; the next lens is another one
    offFollower = made.follower.listen(() => {
      offShown();
      offHover();
      offHover = viewer.hover.version.listen(() => {
        offHover();
        read();
      });
    });
    read();
  };
  const write = () => {
    const lens = seq.lens.value;
    const on = shown.value;
    if (place !== lens.place) {
      unfollow();
      lenses?.dispose();
      lenses = undefined;
      place = lens.place;
    }
    row.show(on && place === 'under');
    if (!lenses && !on) return;
    const first = !lenses;
    lenses ??= createLenses(viewer, {
      place: place === 'under' ? lensIn(row.element) : lensPopover(),
      viewer: LensViewer,
      ...(seq.where ? { where: seq.where } : {}),
      values: { width: ValuesPx, cells: seq.cells ?? {} },
    });
    lenses.positions.set(lens.positions);
    lenses.values.set(lens.values);
    lenses.enabled.set(on);
    if (first) follow(lenses);
  };
  const offs = [seq.lens.listen(write), shown.listen(write)];
  write();
  return () => {
    for (const off of offs) off();
    unfollow();
    lenses?.dispose();
    row.show(false);
  };
}
