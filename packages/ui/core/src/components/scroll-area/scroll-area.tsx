/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ReadonlyState } from '@molstar/core/reactive';
import type { ElementProps } from '../../dom/index.js';
import { drag, observeResize, on, onCleanup, watch } from '../../dom/index.js';
import { inlineSign } from '../../dom/inline-scroll.js';
import { classes } from './_generated/scroll-area.module.css.js';

/** The thumb never gets smaller than this (px). */
const MinThumb = 16;
/** Scrollbars stay shown this long after the last scroll (ms). */
const ScrollingMs = 500;

/** Which way an area scrolls. */
export type ScrollAxis = 'y' | 'x' | 'both';

export type ScrollAreaProps = Omit<ElementProps<HTMLDivElement>, 'class'> & {
  /** The area: its size in the layout (flex, max-height), its surface and edges (background, radius, hairlines). */
  class?: string;
  /** The content inside: its layout (display, padding, gap). Role, aria, ref and events also go to the content. */
  contentClass?: string;
  /** Which way it scrolls: down (default), across, or both; followed when it turns (a band moved to a side). */
  axis?: ScrollAxis | ReadonlyState<ScrollAxis>;
  /** The scrolling element (to read or set its scroll position). */
  viewportRef?: (viewport: HTMLDivElement) => void;
  /**
   * Reaches into its parent's side padding (`--msui-scroll-edge`, default 4px, a panel's inset), so its scrollbar sits
   * at the panel's edge while the content keeps its inset: for lists that fill a panel (trees, inspectors).
   */
  edge?: boolean;
  /**
   * For content with no inset of its own at its end (a legend, a table, a band): while it overflows, the content gives
   * the bar 8px of its own (`padding-inline-end`; across: at the foot), so the bar never lies over text. An inset of
   * 12px (a menu's, a popover's) holds the bar without it.
   */
  gutter?: boolean;
  /**
   * At its ends, the wheel goes on to what scrolls around it (a list inline in a panel); by default it stops here (a
   * panel, a popover).
   */
  chain?: boolean;
  /**
   * The edges' fade where there is more to scroll (default on). A virtual list turns it off: the fade is a mask that a
   * scroll-driven animation changes every scroll frame, a repaint of the whole area on the main thread while it
   * scrolls, which a list that also swaps its rows cannot afford.
   */
  fade?: boolean;
};

/**
 * A scrolling area that looks the same everywhere: thin overlay scrollbars (no room taken, shown on hover and while
 * scrolling, hidden when nothing overflows; an `edge` area, a list that fills a panel, keeps its bar while it
 * overflows) and edges that fade where there is more to scroll (reset.css). Every area
 * of the UI that scrolls uses it; its bar never lies over text (`gutter`, styles §8.4).
 */
export function ScrollArea(props: ScrollAreaProps) {
  const {
    class: rootClass,
    contentClass,
    axis: way = 'y',
    viewportRef,
    edge,
    gutter,
    chain,
    fade = true,
    children,
    ...contentProps
  } = props;
  let root!: HTMLDivElement;
  let viewport!: HTMLDivElement;
  let content!: HTMLDivElement;
  const bars: { y?: Bar; x?: Bar } = {};
  const turns = typeof way === 'object' ? way : undefined;
  const axisNow = () => turns?.value ?? (way as ScrollAxis);

  // Geometry, recomputed on scroll and resize; sizes written only when they change.
  const update = () => {
    if (!viewport) return;
    // a bar across the way it scrolls now (`axis` turned) overflows by nothing
    const axis = axisNow();
    if (bars.y) layoutBar(bars.y, viewport.clientHeight, axis === 'x' ? 0 : viewport.scrollHeight, viewport.scrollTop);
    if (bars.x) layoutBar(bars.x, viewport.clientWidth, axis === 'y' ? 0 : viewport.scrollWidth, scrollOf(bars.x));
  };
  const layoutBar = (bar: Bar, visible: number, total: number, position: number) => {
    const overflows = total - visible > 1;
    if (overflows !== bar.overflows) {
      bar.overflows = overflows;
      root.toggleAttribute(bar.axis === 'y' ? 'data-overflow-y' : 'data-overflow-x', overflows);
    }
    if (!overflows) return;
    const sign = bar.axis === 'x' ? inlineSign(viewport) : 1;
    if (sign !== bar.sign) {
      bar.sign = sign;
      bar.offset = -1;
    }
    const track = bar.axis === 'y' ? bar.track.clientHeight : bar.track.clientWidth;
    const size = Math.max(MinThumb, Math.round((track * visible) / total));
    if (size !== bar.size) {
      bar.size = size;
      if (bar.axis === 'y') bar.thumb.style.height = `${size}px`;
      else bar.thumb.style.width = `${size}px`;
    }
    bar.travel = track - size;
    bar.range = total - visible;
    const offset = Math.round((bar.travel * Math.min(Math.max(position, 0), bar.range)) / bar.range);
    if (offset !== bar.offset) {
      bar.offset = offset;
      bar.thumb.style.transform = bar.axis === 'y' ? `translateY(${offset}px)` : `translateX(${sign * offset}px)`;
    }
  };

  // Shown while scrolling, for a moment after.
  let scrollingTimer: ReturnType<typeof setTimeout> | undefined;
  const stopScrolling = () => {
    scrollingTimer = undefined;
    root.removeAttribute('data-scrolling');
  };
  const onScroll = () => {
    update();
    if (scrollingTimer === undefined) root.setAttribute('data-scrolling', '');
    else clearTimeout(scrollingTimer);
    scrollingTimer = setTimeout(stopScrolling, ScrollingMs);
  };

  const scrollTo = (bar: Bar, value: number) => {
    if (bar.axis === 'y') viewport.scrollTop = value;
    else viewport.scrollLeft = inlineSign(viewport) * value;
  };
  const scrollOf = (bar: Bar) => (bar.axis === 'y' ? viewport.scrollTop : inlineSign(viewport) * viewport.scrollLeft);
  // from the start of the way it scrolls: from the right, right to left
  const along = (bar: Bar, e: PointerEvent) => (bar.axis === 'y' ? e.clientY : bar.sign * e.clientX);

  // A press on the thumb drags it; on the track it jumps there (the thumb centred on the pointer) and drags on. The
  // drag's listeners are attached once (`drag`, dom/scoped.ts: every end path ends it), acting while a drag is on.
  const dragBar = (bar: Bar) =>
    drag<{ start: number; scroll: number }>(bar.track, {
      start: (e) => {
        if (e.button !== 0 || !bar.overflows) return undefined;
        e.preventDefault();
        if (e.target !== bar.thumb && bar.travel > 0) {
          const r = bar.track.getBoundingClientRect();
          const at = along(bar, e) - (bar.axis === 'y' ? r.top : bar.sign > 0 ? r.left : -r.right) - bar.size / 2;
          scrollTo(bar, (Math.min(Math.max(at, 0), bar.travel) / bar.travel) * bar.range);
        }
        bar.track.setAttribute('data-dragging', '');
        return { start: along(bar, e), scroll: scrollOf(bar) };
      },
      move: (ev, d) => {
        if (bar.travel > 0) scrollTo(bar, d.scroll + ((along(bar, ev) - d.start) / bar.travel) * bar.range);
      },
      end: () => bar.track.removeAttribute('data-dragging'),
    });

  const scrollbar = (which: 'y' | 'x') => {
    const thumb = (<div class={classes.thumb} />) as HTMLDivElement;
    const track = (
      <div
        class={classes.scrollbar}
        data-orientation={which === 'y' ? 'vertical' : 'horizontal'}
        aria-hidden="true"
        // Like a native scrollbar, a press does not take focus.
        onMouseDown={(e) => e.preventDefault()}
      >
        {thumb}
      </div>
    ) as HTMLDivElement;
    const bar: Bar = {
      axis: which,
      track,
      thumb,
      overflows: false,
      size: -1,
      offset: -1,
      travel: 0,
      range: 0,
      sign: 1,
    };
    dragBar(bar);
    bars[which] = bar;
    return track;
  };

  root = (
    <div
      class={`${classes.root} ${rootClass ?? ''}`}
      data-axis={way}
      data-edge={edge ? '' : undefined}
      data-gutter={gutter ? '' : undefined}
      data-chain={chain ? '' : undefined}
      data-no-fade={fade ? undefined : ''}
    >
      <div
        class={classes.viewport}
        ref={(el) => {
          viewport = el;
          viewportRef?.(el);
        }}
      >
        <div
          {...contentProps}
          class={`${classes.content} ${contentClass ?? ''}`}
          ref={(el: HTMLDivElement) => {
            content = el;
            contentProps.ref?.(el);
          }}
        >
          {children}
        </div>
      </div>
      {way !== 'x' ? scrollbar('y') : null}
      {way !== 'y' ? scrollbar('x') : null}
    </div>
  ) as HTMLDivElement;

  // in its scope, as the drag's: none left on what is gone or paused
  on(viewport, 'scroll', onScroll);
  // The viewport (the area resized) and the content (items added, opened, removed) change what overflows.
  observeResize(viewport, update)?.observe(content);
  onCleanup(() => {
    if (scrollingTimer !== undefined) clearTimeout(scrollingTimer);
  });
  if (turns) watch([turns], update);
  queueMicrotask(update);
  return root;
}

interface Bar {
  axis: 'y' | 'x';
  track: HTMLDivElement;
  thumb: HTMLDivElement;
  overflows: boolean;
  /** Thumb size, offset, how far it can move (px), and how far the content can scroll (px). */
  size: number;
  offset: number;
  travel: number;
  range: number;
  /** Which way the text runs across (`inlineSign`); 1 down. */
  sign: 1 | -1;
}
