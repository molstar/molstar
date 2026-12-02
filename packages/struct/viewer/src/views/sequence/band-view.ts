/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The sequence band's chunk (viewer › Sequence): the plugin's one Seq* viewer (made at its first use, its link to the
// structure the plugin's) mounted with Seq*'s canvas, on the canvas's ink (its color under the tracks, the wells
// tinted from it, no frame of its own: `inkProperties`), no head and no controls of its own: what it shows is the Sequence node's to set.
// The ruler's rail is the band's range brush: the `navigator` behavior registered on the viewer while a band is
// mounted (the plugin composes Seq* headless, without it). The legend (the band's colors, while the Sequence node's
// Legend is on) is a row under the tracks, in the same ink. Loaded at the band's first show.

import { defineStyles } from '@molstar/ui/styles/registry';
import type { CanvasInk } from '@molstar/ui/stage/canvas-ink';
import type { StageModel } from '@molstar/ui/stage/stage-model';
import { readCssTokens } from '@molstar/seq-viewer/canvas';
import { NavigatorProvider } from '@molstar/seq-viewer/behaviors';
import { defineViewerExtension } from '@molstar/seq-viewer/extension';
import { mountCanvas } from '@molstar/seq-viewer/mount';
import { mountLegend } from '@molstar/seq-viewer/mount-legend';
import type { StructPlugin } from '@molstar/struct-plugin';
import { hoverRelay } from '../../stage.js';
import { bandContentHeight } from './sequence-band.js';
import type {} from '@molstar/struct-plugin/default';

/** The band's element (the pane's body, scrolled when the chains outgrow it). */
export const BandAttribute = 'data-struct-sequence-band';
/** The legend's row under the tracks. */
export const LegendAttribute = 'data-struct-sequence-legend';

// The band's layout (viewer › Sequence, Join): it fills its pane however tall the pane is resized (one background below
// the tracks, the band's, never the pane's own), scrolls the chains that outgrow it, and insets its tracks.
defineStyles(
  'struct-viewer/sequence-band',
  `@layer msui.components {
  [${BandAttribute}] {
    height: 100%;
    flex: 1 0 auto;
    overflow-x: hidden;
    overflow-y: auto;
    box-sizing: border-box;
    /* No padding of its own: Seq*'s frame insets the tracks' wells 8px from the band's edges, the stage's toolbar's
       inset from the canvas's (the author: "the padding/margin around the sequence is bigger than for the toolbar") */
    padding: 0;
  }
}`,
);

/**
 * The ruler rail's gestures (viewer › Sequence, Brush): a press on the rail pans or zooms the window, a sweep zooms to
 * the region, a double-click fits. Registered on the plugin's viewer while a band is mounted, counted per mount.
 */
export const BandBrush = defineViewerExtension({
  id: 'struct-band',
  version: '1.0.0',
  // the language versions it was written against (its only part is a behavior: no entry of the language's)
  requires: '0.11',
  registry: [],
  behaviors: [{ provider: NavigatorProvider }],
});

/**
 * Seq*'s tokens over the canvas's ink (viewer › Sequence, Ink), as the CSS properties Seq* reads its table from: the
 * view's background is the canvas's color, so the band is drawn on the canvas, not on a card; the tracks' wells are
 * `@molstar/ui`'s well on content's own color (`--msui-surface-well`: that color under the ink theme's text at its well
 * mix, a dark theme's larger), read on the band's element where `--msui-bg` is the canvas's color; the text, accent and
 * residue colors are the ink theme's (`data-msui-theme`).
 */
export function inkProperties(ink: CanvasInk): Readonly<Record<string, string>> {
  return { '--msui-bg': ink.color, '--seq-track': 'var(--msui-surface-well)' };
}

/**
 * The legend row's height before the page has laid it out (a DOM with no layout): one compact line of swatches and its
 * padding. Measured once laid out.
 */
export const LegendRowPx = 24;

/**
 * The legend under the tracks while the Sequence node's Legend is on (`sequence.set-legend`): Seq*'s legend of the
 * band's colors, compact and in a row (a legend card, in the band). Tells its height (0 while off) to `height`;
 * returns its disposer.
 */
function legendRow(
  plugin: StructPlugin,
  viewer: Parameters<typeof mountLegend>[1],
  el: HTMLElement,
  height: (px: number) => void,
): () => void {
  const row = el.ownerDocument.createElement('div');
  row.setAttribute(LegendAttribute, '');
  Object.assign(row.style, { padding: '0 8px 4px' });
  el.append(row);
  let off: (() => void) | undefined;
  const measure = () => height(off ? row.offsetHeight || LegendRowPx : 0);
  const sub = plugin.models.sequence.legend.subscribe((on) => {
    // hidden while off: an empty row takes no room (the band's content never overflows its height)
    row.hidden = !on;
    if (on && !off) off = mountLegend(row, viewer, { form: 'compact', orient: 'horizontal', channels: 'collapse' });
    else if (!on && off) {
      off();
      off = undefined;
    }
    measure();
  });
  // its wrapped lines, once laid out
  const observer = typeof ResizeObserver === 'function' ? new ResizeObserver(measure) : undefined;
  observer?.observe(row);
  return () => {
    sub.unsubscribe();
    observer?.disconnect();
    off?.();
    row.remove();
  };
}

/**
 * Mounts the band into `host`: Seq*'s canvas of the plugin's sequence viewer; with a stage, on its color and in its
 * ink (the band is the canvas's, not a panel). Returns its unmount.
 */
export function mountBand(plugin: StructPlugin, host: HTMLElement, stage?: StageModel): () => void {
  const el = host.ownerDocument.createElement('div');
  el.setAttribute(BandAttribute, '');
  host.append(el);
  const offs: (() => void)[] = [];
  let container: Element | undefined;
  let gone = false;
  let viewerOf: { setTokens(t: ReturnType<typeof readCssTokens>): boolean } | undefined;
  // the band's own inset over its tracks (its padding, as laid out; none in a DOM with no layout): read at the mount
  // and at each ink, never a frame
  const readInset = () => Number.parseFloat(el.ownerDocument.defaultView?.getComputedStyle(el).paddingTop ?? '') || 0;
  let inset = readInset();
  /** Says the band's room again (its inset or its pane moved): set once the viewer is mounted. */
  let roomChanged = () => {};
  if (stage) {
    // the canvas's hover label for the band's hover too (viewer › Sequence, Hover label): its pointer relayed to the
    // stage; a leave relayed when the band goes under the pointer
    const relay = hoverRelay(el);
    const move = (e: PointerEvent) => relay.move(e.clientX, e.clientY, e.buttons);
    const leave = () => relay.leave();
    el.addEventListener('pointermove', move);
    el.addEventListener('pointerleave', leave);
    offs.push(() => {
      el.removeEventListener('pointermove', move);
      el.removeEventListener('pointerleave', leave);
      relay.dispose();
    });
    // the canvas's color and ink: Seq* reads its tokens from the nearest `data-msui-theme` (its theme's source), and
    // again here at each ink (a color of the same theme moves no attribute it watches)
    const sub = stage.ink.subscribe((ink) => {
      // visual-language-ignore: the band's backdrop is the canvas's own color (the app's), as the stage's band is
      el.style.background = ink.color;
      for (const [k, v] of Object.entries(inkProperties(ink))) el.style.setProperty(k, v);
      el.setAttribute('data-msui-theme', ink.theme);
      if (container && viewerOf) viewerOf.setTokens(readCssTokens(container));
      inset = readInset();
      roomChanged();
    });
    offs.push(() => sub.unsubscribe());
  }
  void plugin.models.sequence.viewer().then(
    (viewer) => {
      if (gone) return;
      // a page with no 2D canvas (a test's DOM) has no band to draw: the pane stays empty, the plugin's link stays
      try {
        offs.push(mountCanvas(viewer, el));
        container = el.firstElementChild ?? undefined;
        viewerOf = viewer;
      } catch {
        el.setAttribute('data-unavailable', '');
      }
      // the height the band's content wants (viewer › Sequence, Height): Seq*'s laid-out tracks (its canvas is as tall
      // as its content) and the legend row, told at each frame drawn and each legend change
      const wanted = bandContentHeight(plugin);
      let legend = 0;
      const tell = () => {
        if (viewer.height > 0) wanted.set(viewer.height + legend + inset);
      };
      // the band's room (its pane's height, else its host's) less its inset and legend: what a text fills (Seq*'s
      // `setFillHeight`: its lines wrap across the width and scroll inside past it, one scrollbar)
      const pane = host.closest('[data-pane]') ?? host;
      roomChanged = () => {
        const room = (pane as HTMLElement).clientHeight;
        viewer.setFillHeight(room > 0 ? Math.max(0, room - inset - legend) : undefined);
      };
      const resized = typeof ResizeObserver === 'function' ? new ResizeObserver(() => roomChanged()) : undefined;
      resized?.observe(pane);
      roomChanged();
      offs.push(() => {
        resized?.disconnect();
        viewer.setFillHeight(undefined);
      });
      offs.push(
        legendRow(plugin, viewer, el, (px) => {
          legend = px;
          roomChanged();
          tell();
        }),
      );
      const drawn = viewer.drawn.subscribe(tell);
      // gone: its height no longer known (the next band tells its own once drawn)
      offs.push(() => {
        drawn.unsubscribe();
        wanted.set(undefined);
      });
      // the brush while the band is mounted (its undo when it goes, or at once when it went while registering)
      void viewer.extend(BandBrush).then(
        (undo) => (gone ? undo() : offs.push(undo)),
        () => undefined,
      );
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
