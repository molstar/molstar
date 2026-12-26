/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The bands over the canvas (viewer › Stage, Bands): each `stage-top` part is the shell's band at the top (ui shell
// §2.1, Bands: its fit to its content, its cap, the person's kept size, the fit again; on demand: out of the layout while
// closed, its view unmounted, its kept size remembered), shown while its `shown(viewer)` holds. What stays the viewer's:
// when it shows, and its content's height told to the shell (`contentHeight`, known before the band draws).

import type { ShellModel } from '@molstar/ui/shell/shell-model';
import type { StageTopPart } from './spec.js';
import type { StructViewer } from './viewer.js';

/** Binds a `stage-top` part to its band; returns its disposer. */
export function bindBand(shell: ShellModel, part: StageTopPart, viewer: StructViewer): () => void {
  const { id } = part;
  const subs = [part.shown(viewer).subscribe((on) => (on ? shell.show(id) : void shell.close(id)))];
  // its content's height, the one the shell fits it to (ui shell §2.1, Bands: the view's input): told as it changes, as
  // the band comes back (its view forgets it as it goes) and over any other measure told meanwhile (the band's own
  // observer): the part's wins, and until it knows, its `heightPx` (the "Loading…" line is no height of a band's)
  const wanted = part.contentHeight?.(viewer);
  if (wanted) {
    const tell = () => {
      const box = shell.bands.boxOf(id);
      if (box && box.content !== wanted.value) shell.bands.setContent(id, wanted.value);
    };
    subs.push(wanted.subscribe(tell), shell.bands.geometry.subscribe(tell));
  }
  return () => {
    for (const s of subs) s.unsubscribe();
  };
}
