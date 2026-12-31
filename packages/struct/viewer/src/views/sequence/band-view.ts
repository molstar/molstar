/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The sequence band's chunk (viewer › Sequence): the plugin's one Seq* viewer (made at its first use, its link to the
// structure the plugin's) mounted with Seq*'s canvas, on the canvas's ink (its color under the tracks, the wells
// tinted from it, no frame of its own: `inkProperties`), no head, and one control of its own, there only while it is
// zoomed: Seq*'s fit control, the way back to the whole sequence. What it shows is the Sequence node's to set.
// The ruler's rail is the band's range brush: the `navigator` behavior registered on the viewer while a band is
// mounted (the plugin composes Seq* headless, without it). The legend (the band's colors, while the Sequence node's
// Legend is on) is a row under the tracks, in the same ink; its lens is `band-lens.ts`'s. Loaded at the band's first show.

import type { ReadonlyState } from '@molstar/core/reactive';
import { markRoot } from '@molstar/ui/styles/root';
import { ScrollArea } from '@molstar/ui/components/scroll-area/scroll-area';
import { createRoot, render } from '@molstar/ui/dom';
import { defineStyles } from '@molstar/ui/styles/registry';
import type { CanvasInk } from '@molstar/ui/stage/canvas-ink';
import type { StageModel } from '@molstar/ui/stage/stage-model';
import { NavigatorProvider } from '@molstar/seq-viewer/behaviors';
import { defineViewerExtension } from '@molstar/seq-viewer/extension';
import { mountCanvas } from '@molstar/seq-viewer/mount';
import { fitControlMount } from '@molstar/seq-viewer/mount-fit-control';
import { mountLegend } from '@molstar/seq-viewer/mount-legend';
import type { StructPlugin } from '@molstar/struct-plugin';
import { openRouteMenu } from '@molstar/ui/components/context-menu/menu-routes';
import { menuGestures } from '../selection/canvas-menu.js';
import { menuAbout, menuRoot } from '../selection/canvas-menus.js';
import { bandTargetAt, keyTarget, type StageMenuHost, stageMenus } from '../selection/stage-menus.js';
import { aloneMenuHost } from '../selection/viewer-menus.js';
import { bandLens } from './band-lens.js';
import { LeftOutRows } from './left-out-rows.js';
import { bandContentHeight, shownLeftOut } from './sequence-band.js';
import type {} from '@molstar/struct-plugin/default';

/** The band's element (the pane's body, scrolled when the chains outgrow it). */
export const BandAttribute = 'data-struct-sequence-band';
/** The legend's row under the tracks. */
export const LegendAttribute = 'data-struct-sequence-legend';
/** The row of the tracks left out. */
export const LeftOutAttribute = 'data-struct-sequence-left-out';
/** The lens's row under the tracks (`sequence.set-lens`, `under`). */
export const LensAttribute = 'data-struct-sequence-lens';

// The band's layout (viewer › Sequence, Join): it fills its pane however tall the pane is resized (one background below
// the tracks, the band's, never the pane's own), scrolls the chains that outgrow it (`ScrollArea`), and insets its tracks.
defineStyles(
  'struct-viewer/sequence-band',
  `@layer msui.components {
  [${BandAttribute}] {
    height: 100%;
    flex: 1 0 auto;
    display: flex;
    flex-direction: column;
    overflow: hidden;
    box-sizing: border-box;
    /* No padding of its own: Seq*'s frame insets the tracks' wells 8px from the band's edges, the stage's toolbar's
       inset from the canvas's (the author: "the padding/margin around the sequence is bigger than for the toolbar") */
    padding: 0;
  }
  /* in the height a page gives it, a ring that its width decides is in the middle */
  [${BandAttribute}][data-fit] {
    justify-content: safe center;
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
  requires: '0.14',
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

/** A left-out track's row before the page has laid it out, as `LegendRowPx`. */
const LeftOutPx = 32;

/** The lens row's height before the page has laid it out, as `LegendRowPx`. */
const LensRowPx = 96;

/**
 * A row of the band under its tracks: hidden while off, so an empty row takes no room (the band's content never
 * overflows its height). Tells its height (0 while off) to `height`: at each change, and once laid out.
 */
function bandRow(el: HTMLElement, attribute: string, padding: string, unlaid: number, height: (px: number) => void) {
  const element = el.ownerDocument.createElement('div');
  element.setAttribute(attribute, '');
  Object.assign(element.style, { padding });
  element.hidden = true;
  el.append(element);
  const measure = () => height(element.hidden ? 0 : element.offsetHeight || unlaid);
  const observer = typeof ResizeObserver === 'function' ? new ResizeObserver(measure) : undefined;
  observer?.observe(element);
  return {
    element,
    show(on: boolean) {
      element.hidden = !on;
      measure();
    },
    dispose() {
      observer?.disconnect();
      element.remove();
    },
  };
}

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
  const row = bandRow(el, LegendAttribute, '0 8px 4px', LegendRowPx, height);
  let off: (() => void) | undefined;
  const sub = plugin.models.sequence.legend.subscribe((on) => {
    if (on && !off)
      off = mountLegend(row.element, viewer, { form: 'compact', orient: 'horizontal', channels: 'collapse' });
    else if (!on && off) {
      off();
      off = undefined;
    }
    row.show(on);
  });
  return () => {
    sub.unsubscribe();
    off?.();
    row.dispose();
  };
}

/** The tracks left out, under those drawn: each why, with Retry (viewer › Sequence, Left out). */
function leftOutRow(plugin: StructPlugin, el: HTMLElement, height: (px: number) => void): () => void {
  const row = bandRow(el, LeftOutAttribute, '4px 8px', LeftOutPx, height);
  // in a band alone nothing around it is the UI's
  markRoot(row.element);
  const left = shownLeftOut(plugin);
  const stop = createRoot((dispose) => {
    render(() => LeftOutRows({ plugin, left }), row.element);
    return dispose;
  });
  const sub = left.subscribe((l) => row.show(l.length > 0));
  return () => {
    sub.unsubscribe();
    stop();
    row.dispose();
  };
}

/**
 * The band's menus (viewer › Selection › Menus): a right click, the menu key, and a press held on touch unless the lens
 * is on, whose a held press is.
 */
function bandMenus(host: StageMenuHost, rows: HTMLElement): () => void {
  const el = rows.querySelector<HTMLElement>('[role="application"]')!;
  const menus = stageMenus(host);
  const { plugin } = host;
  const seq = plugin.models.sequence;
  // a band alone is in no UI root: its menus have one
  const page = menuRoot(el);
  const opened = { keyboard: true, from: el, root: page.root, ...menuAbout(plugin) };
  const off = menuGestures(el, {
    slopPx: plugin.config.interaction.clickSlopPx.pointer,
    open(at, held) {
      if (held && seq.lens.value.on && seq.style.value === 'tracks') return false;
      const rect = el.getBoundingClientRect();
      openRouteMenu(menus, bandTargetAt(host, at.x - rect.left, at.y - rect.top), at, opened);
      return undefined;
    },
    key: () => void openRouteMenu(menus, keyTarget(host, 'sequence'), { below: el }, opened),
  });
  return () => {
    off();
    page.end();
  };
}

/** An element's own padding above and below, px: a page's, about a band that fits it. */
function paddingOf(el: HTMLElement): number {
  const css = el.ownerDocument.defaultView?.getComputedStyle(el);
  return (Number.parseFloat(css?.paddingTop ?? '') || 0) + (Number.parseFloat(css?.paddingBottom ?? '') || 0);
}

/**
 * Mounts the band into `host`: Seq*'s canvas of the plugin's sequence viewer; with a stage, on its color and in its
 * ink (the band is the canvas's, not a panel); `menus`: what its menus are over, in a viewer the viewer's; `most`: the
 * most it may be tall, which a ring in it fits (`host`: its host's height, the page's own). Returns its unmount.
 */
export function mountBand(
  plugin: StructPlugin,
  host: HTMLElement,
  stage?: StageModel,
  menus: StageMenuHost = aloneMenuHost(plugin),
  most?: ReadonlyState<number | undefined> | 'host',
): () => void {
  const el = host.ownerDocument.createElement('div');
  el.setAttribute(BandAttribute, '');
  if (most === 'host') el.setAttribute('data-fit', '');
  host.append(el);
  const offs: (() => void)[] = [];
  // what it scrolls: its bar in a gutter of its own, never over a letter; at its end the wheel goes on (ui styles §8.4)
  const rows = host.ownerDocument.createElement('div');
  createRoot((dispose) => {
    el.append(ScrollArea({ gutter: true, chain: true, fade: false, children: rows }) as HTMLElement);
    offs.push(dispose);
  });
  let gone = false;
  // the band's own inset over its tracks (its padding, as laid out; none in a DOM with no layout): read at the mount
  // and at each ink, never a frame
  const readInset = () => Number.parseFloat(el.ownerDocument.defaultView?.getComputedStyle(el).paddingTop ?? '') || 0;
  let inset = readInset();
  /** Says the band's room again (its inset or its pane moved): set once the viewer is mounted. */
  let roomChanged = () => {};
  if (stage) {
    // the canvas's color and ink: Seq* reads its tokens from here (its theme's source), and again as they change (it
    // follows the theme and the colors set around it)
    const sub = stage.ink.subscribe((ink) => {
      // visual-language-ignore: the band's backdrop is the canvas's own color (the app's), as the stage's band is
      el.style.background = ink.color;
      for (const [k, v] of Object.entries(inkProperties(ink))) el.style.setProperty(k, v);
      el.setAttribute('data-msui-theme', ink.theme);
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
        offs.push(mountCanvas(viewer, rows));
        offs.push(fitControlMount(viewer, rows));
        offs.push(bandMenus(menus, rows));
      } catch {
        el.setAttribute('data-unavailable', '');
      }
      // the height the band's content wants (viewer › Sequence, Height): Seq*'s laid-out tracks (its canvas is as tall
      // as its content) and the legend row, told at each frame drawn and each legend change
      const wanted = bandContentHeight(plugin);
      let legend = 0;
      let lens = 0;
      let left = 0;
      const tell = () => {
        if (viewer.height > 0) wanted.set(viewer.height + lens + left + legend + inset);
      };
      // the band's room (its host's height) less its inset, lens and legend: what a text fills (Seq*'s
      // `setFillHeight`: its lines wrap across the width and scroll inside past it, one scrollbar)
      roomChanged = () => {
        const room = host.clientHeight;
        const rest = inset + lens + left + legend;
        viewer.setFillHeight(room > 0 ? Math.max(0, room - rest) : undefined);
        // a ring fits the most the band may be, not what it is: the band follows it
        const tallest = most === 'host' ? Math.max(0, room - paddingOf(host)) || undefined : most?.value;
        viewer.setMostHeight(tallest === undefined ? undefined : tallest - rest);
      };
      const resized = typeof ResizeObserver === 'function' ? new ResizeObserver(() => roomChanged()) : undefined;
      resized?.observe(host);
      const told = most === 'host' ? undefined : most?.subscribe(() => roomChanged());
      roomChanged();
      offs.push(() => {
        resized?.disconnect();
        told?.unsubscribe();
        viewer.setFillHeight(undefined);
        viewer.setMostHeight(undefined);
      });
      // its picture's own inset with it: its tracks' wells in line with the band's
      const lensRow = bandRow(rows, LensAttribute, '0 2px 4px', LensRowPx, (px) => {
        if (px === lens) return;
        lens = px;
        roomChanged();
        tell();
      });
      offs.push(lensRow.dispose);
      if (!el.hasAttribute('data-unavailable')) offs.push(bandLens(plugin, viewer, lensRow));
      offs.push(
        leftOutRow(plugin, rows, (px) => {
          left = px;
          roomChanged();
          tell();
        }),
      );
      offs.push(
        legendRow(plugin, viewer, rows, (px) => {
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
