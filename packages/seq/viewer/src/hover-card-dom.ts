/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { shownScale } from '@molstar/core/util/input/event-offset';
import type { MarkdownInline } from '@molstar/core/util/markdown';
import { float, type FloatHandle } from '@molstar/ui/components/popover/float';
import { createRoot, onCleanup } from '@molstar/ui/dom/scope';
import {
  type CardBox,
  cardHasLink,
  type HoverCardLens,
  type HoverCardPlace,
  type HoverCardPort,
  type HoverCardShowOptions,
  placeCard,
} from './hover-card.js';

// The hover card's DOM (_spec/composition.md "Ports", Hover card), a lazy chunk (`mount-hover-card.ts`): `@molstar/ui`'s primitives over the canvas: a
// surface (`msui-surface`: its tokens, its squircle where the browser draws one, its shadow as what floats), a header
// with the title and a form of rows (`msui-form`, `msui-label`, `msui-value`). DOM over the canvas: never in the draw
// lists, never in an export. Hidden from assistive technology: the live region says the same words (Announcements).
// Floated as the library's parts are (`float`: the top layer, following the page, away with its anchor), tied to a seat in
// the canvas's element at the anchor's box, where `placeCard` says at its measured size (the place's suggestion is for an
// estimated size): inside the canvas, or the window where the canvas has no room clear of the anchor. Its width is capped
// (`maxWidth`) and bounds the value column: a long value wraps there (at `,` `;` `|` `:` first, anywhere in a token
// with none) to `hover.tooltipLines`, then an ellipsis. A row's Markdown (a tooltip's) is drawn as elements, never
// HTML; a card with a link takes the pointer (entered across the gap, its link run through the viewer's commands), one
// without never does.

/** The card's widest, CSS px: the value column wraps within it. */
export const CardMaxPx = 320;

/** Where a long value may break besides its spaces: after these, a zero-width space (shown, never read: aria-hidden). */
const Breaks = /([,;|:])(?=\S)/g;

/** A value's text with its break opportunities. */
export const breakable = (text: string) => text.replace(Breaks, '$1​');

/** A row's Markdown as elements (strong, emphasis, code, a link a button-like anchor, a break), into `into`. */
function drawRich(doc: Document, into: HTMLElement, nodes: readonly MarkdownInline[], link: (href: string) => void) {
  for (const n of nodes) {
    if (n.kind === 'text') into.append(doc.createTextNode(breakable(n.text)));
    else if (n.kind === 'code') {
      const c = doc.createElement('code');
      c.textContent = n.text;
      into.append(c);
    } else if (n.kind === 'break') into.append(doc.createElement('br'));
    else if (n.kind === 'link') {
      const a = doc.createElement('a');
      a.href = '#';
      a.dataset.seqLink = n.href;
      a.addEventListener('click', (e) => {
        e.preventDefault();
        link(n.href);
      });
      drawRich(doc, a, n.children, link);
      into.append(a);
    } else {
      const el = doc.createElement(n.kind === 'strong' ? 'strong' : 'em');
      drawRich(doc, el, n.children, link);
      into.append(el);
    }
  }
}

/** The value column's wrap: within the card's width, to `lines` lines, then an ellipsis. */
function clamp(el: HTMLElement, lines: number) {
  Object.assign(el.style, {
    display: '-webkit-box',
    webkitBoxOrient: 'vertical',
    webkitLineClamp: String(lines),
    overflow: 'hidden',
    overflowWrap: 'anywhere',
    whiteSpace: 'normal',
    minWidth: '0',
  });
  el.style.setProperty('-webkit-line-clamp', String(lines));
  el.style.setProperty('-webkit-box-orient', 'vertical');
}

/** What two boxes share; the first where they share nothing. */
function common(a: CardBox, b: CardBox): CardBox {
  const x = Math.max(a.x, b.x);
  const y = Math.max(a.y, b.y);
  const width = Math.min(a.x + a.width, b.x + b.width) - x;
  const height = Math.min(a.y + a.height, b.y + b.height) - y;
  return width > 0 && height > 0 ? { x, y, width, height } : a;
}

/** Whether a card there lies over the box. */
const covers = (at: { x: number; y: number }, size: { width: number; height: number }, b: CardBox) =>
  at.x < b.x + b.width && b.x < at.x + size.width && at.y < b.y + b.height && b.y < at.y + size.height;

/** @internal `@molstar/ui`'s card, mounted in the canvas's element (or in `mount`): one, reused. */
export function cardDomPort(
  options: { readonly maxWidth?: number; readonly mount?: HTMLElement } = {},
): (container: HTMLElement) => HoverCardPort {
  return (container) => {
    const doc = container.ownerDocument;
    const card = doc.createElement('div');
    card.className = 'msui-surface seq-hover-card';
    card.setAttribute('aria-hidden', 'true');
    Object.assign(card.style, {
      // a popover's own style undone: its place is `float`'s transform
      position: 'fixed',
      display: 'none',
      inset: '0 auto auto 0',
      margin: '0',
      border: '0',
      overflow: 'visible',
      pointerEvents: 'none',
      maxWidth: `${options.maxWidth ?? CardMaxPx}px`,
      boxSizing: 'border-box',
      boxShadow: 'var(--msui-float)',
    });
    // compact: a card is read at a glance (its title a line, its rows a text line each, the value close to its label)
    const title = doc.createElement('div');
    title.className = 'msui-header';
    Object.assign(title.style, { height: 'auto', paddingBlock: 'var(--msui-space-1)', minWidth: '0' });
    const rows = doc.createElement('div');
    rows.className = 'msui-form';
    // the label column as wide as its longest label, the value column the rest of the capped width (never past it)
    rows.style.setProperty('--msui-label', 'max-content');
    Object.assign(rows.style, {
      gridTemplateColumns: 'max-content minmax(0, 1fr)',
      gridAutoRows: 'auto',
      columnGap: 'var(--msui-space-2)',
      paddingBlockEnd: 'var(--msui-space-1)',
    });
    const slot = doc.createElement('div');
    slot.style.cssText = 'display: none; flex: none;';
    card.append(slot, title, rows);
    const pool: [HTMLElement, HTMLElement][] = [];
    const seat = doc.createElement('div');
    seat.className = 'seq-hover-seat';
    Object.assign(seat.style, {
      position: 'absolute',
      left: '0',
      top: '0',
      visibility: 'hidden',
      pointerEvents: 'none',
      // laid out only while a card is tied to it: at its last place it would lengthen the page of a canvas grown shorter
      display: 'none',
    });
    container.append(seat);
    (options.mount ?? container).append(card);
    let place: HoverCardPlace | undefined;
    let side = '';
    let floated: { readonly handle: FloatHandle; end(): void } | undefined;
    /** Where the card is, in the window: `placeCard` in the canvas's px (`scale`: its UI drawn scaled). */
    const settle = (scale: number) => {
      if (lens) {
        const at = lens.place({
          width: card.offsetWidth * scale,
          height: card.offsetHeight * scale,
          lens: slot.offsetHeight * scale,
        });
        side = at.side;
        // its picture stays by the data: the rows are on its other side
        slot.style.order = side === 'above' ? '1' : '';
        card.style.maxHeight = `${Math.max(at.room, slot.offsetHeight * scale) / scale}px`;
        return at;
      }
      const o = container.getBoundingClientRect();
      // how large the canvas is shown, which its own px are turned by; the card is drawn at its UI's `scale`
      const kx = shownScale(o.width, container.offsetWidth);
      const ky = shownScale(o.height, container.offsetHeight);
      const win = doc.defaultView!;
      const { anchor, pointer, view } = place!;
      const size = { width: card.offsetWidth * (scale / kx), height: card.offsetHeight * (scale / ky) };
      const window = {
        x: -o.left / kx,
        y: -o.top / ky,
        width: win.innerWidth / kx,
        height: win.innerHeight / ky,
      };
      let at = size.width && size.height ? placeCard(anchor, pointer, common(view, window), size) : place!;
      if (covers(at, size, anchor)) at = placeCard(anchor, pointer, window, size);
      side = at.side;
      return { x: o.left + at.x * kx, y: o.top + at.y * ky };
    };
    /** A menu open where the card is stays on top (a card shown after it would lie over it): the card is not drawn. */
    const underMenu = ({ x, y }: { x: number; y: number }, scale: number) => {
      const size = { width: card.offsetWidth * scale, height: card.offsetHeight * scale };
      for (const menu of (container.getRootNode() as ParentNode).querySelectorAll('[role="menu"]'))
        if (covers({ x, y }, size, menu.getBoundingClientRect())) return true;
      return false;
    };
    const start = () =>
      createRoot((end) => {
        onCleanup(() => {
          if (card.matches?.(':popover-open')) card.hidePopover?.();
        });
        let drawn = 1;
        const handle = float(card, {
          anchor: seat,
          settle: ({ scale }) => settle((drawn = scale)),
          placed: (at) => {
            card.dataset.side = side;
            card.style.visibility = underMenu(at, drawn) ? 'hidden' : '';
          },
          gone: hide,
        });
        return { handle, end };
      });
    let shown: HoverCardShowOptions | undefined;
    let lens: HoverCardLens | undefined;
    /** Shows the surface where its parts have it: the seat the card's anchor, a lens's the whole view. */
    const put = () => {
      const { style } = seat;
      style.display = '';
      const a = lens ? undefined : place!.anchor;
      style.transform = a ? `translate(${a.x}px, ${a.y}px)` : '';
      style.width = a ? `${a.width}px` : '100%';
      style.height = a ? `${a.height}px` : '100%';
      if (floated) floated.handle.place();
      else floated = start();
    };
    /** Takes the rows away, and the surface with them unless a lens is in it. */
    const clear = () => {
      if (!lens) return hide();
      shown = undefined;
      title.style.display = rows.style.display = 'none';
      card.style.pointerEvents = 'none';
      floated?.handle.place();
    };
    const enter = () => shown?.enter?.();
    const leave = () => shown?.leave?.();
    const hide = () => {
      shown = undefined;
      const f = floated;
      floated = undefined;
      f?.end();
      card.style.display = 'none';
      card.style.pointerEvents = 'none';
      seat.style.display = 'none';
    };
    card.addEventListener('pointerenter', enter);
    card.addEventListener('pointerleave', leave);
    return {
      show(c, at, opts) {
        shown = opts;
        place = at;
        const lines = opts?.lines ?? 3;
        title.textContent = breakable(c.title);
        clamp(title, 2);
        const link = (href: string) => opts?.link?.(href);
        // the rows' elements are kept across shows: made when a card has more rows than any before, hidden past its own
        for (let i = 0; i < c.rows.length; i++) {
          let pair = pool[i];
          if (!pair) {
            const label = doc.createElement('span');
            label.className = 'msui-label';
            const value = doc.createElement('span');
            value.className = 'msui-value msui-num';
            Object.assign(value.style, { textAlign: 'start', paddingInlineStart: '0' });
            rows.append(label, value);
            pool.push((pair = [label, value]));
          }
          const r = c.rows[i];
          pair[0].textContent = '';
          pair[1].textContent = '';
          // a row with no value is its text alone (a tooltip with no label): it spans the row and wraps as a value
          // does (the label column is as wide as its longest label: a long text there would never wrap)
          const alone = !r.value;
          if (alone && r.rich) drawRich(doc, pair[0], r.rich, link);
          else pair[0].textContent = alone ? breakable(r.label) : r.label;
          if (!alone) {
            if (r.rich) drawRich(doc, pair[1], r.rich, link);
            else pair[1].textContent = breakable(r.value);
          }
          pair[0].style.gridColumn = alone ? '1 / -1' : '';
          // shown as clamped boxes (`clamp`'s display: a plain display would drop the line clamp)
          clamp(pair[0], lines);
          clamp(pair[1], lines);
          if (alone) pair[1].style.display = 'none';
        }
        for (let i = c.rows.length; i < pool.length; i++) pool[i][0].style.display = pool[i][1].style.display = 'none';
        // `display`, not `hidden`: the surface's own `display` would win over the attribute's
        rows.style.display = c.rows.length ? '' : 'none';
        // a card with a link takes the pointer (entered across the gap); one without never steals a hover from the data
        card.style.pointerEvents = cardHasLink(c) ? 'auto' : 'none';
        card.style.display = lens ? 'flex' : '';
        put();
      },
      hide: clear,
      lens(l) {
        if (l === lens) return void (l && floated?.handle.place());
        const rowsShown = shown !== undefined;
        lens = l;
        slot.replaceChildren(...(l ? [l.element] : []));
        slot.style.display = l ? '' : 'none';
        slot.style.order = '';
        // the lens gives the surface its width: the rows wrap in it
        card.style.flexDirection = 'column';
        card.style.maxWidth = l ? 'none' : `${options.maxWidth ?? CardMaxPx}px`;
        card.style.maxHeight = '';
        for (const el of [title, rows]) el.style.contain = l ? 'inline-size' : '';
        // and what they do not fit in is not drawn: the surface never grows over the data
        rows.style.minHeight = l ? '0' : '';
        rows.style.overflow = l ? 'hidden' : '';
        if (!l) return rowsShown ? ((card.style.display = ''), put()) : hide();
        if (!rowsShown) title.style.display = rows.style.display = 'none';
        card.style.display = 'flex';
        put();
      },
      dispose() {
        lens = undefined;
        hide();
        card.removeEventListener('pointerenter', enter);
        card.removeEventListener('pointerleave', leave);
        card.remove();
        seat.remove();
      },
    };
  };
}
