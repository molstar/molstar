/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The sequence band's chunk (viewer › Sequence): the plugin's one Seq* viewer (made at its first use, its link to the
// structure the plugin's) mounted with Seq*'s canvas, on the canvas's background and in its ink, no head and no
// controls of its own: what it shows is the Sequence node's to set. Loaded at the band's first show.

import type { StageModel } from '@molstar/ui/stage/stage-model';
import { mountCanvas } from '@molstar/seqx-viewer/mount';
import type { StructPlugin } from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';

/** The band's element (the pane's body, scrolled when the chains outgrow it). */
export const BandAttribute = 'data-struct-sequence-band';

/**
 * Mounts the band into `host`: Seq*'s canvas of the plugin's sequence viewer; with a stage, on its color and in its
 * ink (the band is the canvas's, not a panel). Returns its unmount.
 */
export function mountBand(plugin: StructPlugin, host: HTMLElement, stage?: StageModel): () => void {
  const el = host.ownerDocument.createElement('div');
  el.setAttribute(BandAttribute, '');
  Object.assign(el.style, { height: '100%', overflowY: 'auto', overflowX: 'hidden', boxSizing: 'border-box' });
  host.append(el);
  const offs: (() => void)[] = [];
  if (stage) {
    // the canvas's color and ink: Seq* reads its tokens from the nearest `data-msui-theme` (its theme's source)
    const sub = stage.ink.subscribe((ink) => {
      // visual-language-ignore: the band's backdrop is the canvas's own color (the app's), as the stage's band is
      el.style.background = ink.color;
      el.setAttribute('data-msui-theme', ink.theme);
    });
    offs.push(() => sub.unsubscribe());
  }
  let gone = false;
  void plugin.models.sequence.viewer().then(
    (viewer) => {
      if (gone) return;
      // a page with no 2D canvas (a test's DOM) has no band to draw: the pane stays empty, the plugin's link stays
      try {
        offs.push(mountCanvas(viewer, el));
      } catch {
        el.setAttribute('data-unavailable', '');
      }
    },
    // the plugin disposed while the viewer was made: nothing to mount
    () => undefined,
  );
  return () => {
    gone = true;
    for (const off of offs.reverse()) off();
    el.remove();
  };
}
