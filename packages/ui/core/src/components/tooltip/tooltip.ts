/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { eventTarget, observeResize, on, restartable } from '../../dom/index.js';
import { inputRest } from '../../input/rest.js';
import { editsText } from '../../keys/keys.js';
import { classes } from './_generated/tooltip.module.css.js';

/** Shown after the pointer rests this long; moving to the next item of the group while one is shown switches at once. */
const ShowDelayMs = 350;
/** After a tip hides, the next anchor of its group still shows at once for this long (the pointer crossing the gap). */
const GroupGraceMs = 300;

/**
 * The events a layer answered: a layer inside another (a shell's in the app's root) answers what happens in it, and the
 * outer one leaves it, so one pointer shows one tip (the nearest layer's: the inner's listeners run first).
 */
const answered = new WeakSet<Event>();
const answer = (e: Event) => !answered.has(e) && (answered.add(e), true);

/** What carries a tip: a title, an element's own text while cut, a row's parts while one is cut. */
const Anchors = '[data-tip], [data-tip-overflow], [data-tip-row]';

/** The containers that are a tooltip group without `data-tip-group`: composite widgets and lists' rows. */
const ImplicitGroups =
  '[role="toolbar"], [role="menu"], [role="menubar"], [role="listbox"], [role="tree"], [role="tablist"], [role="grid"], [role="list"], ul, ol';

/**
 * The tooltip group of an anchor: its nearest ancestor with `data-tip-group` (`none` opts out: no group), else an
 * implicit one (ux-principles §6). Its tip shows at once after another of the same group's; others wait.
 */
function groupOf(el: HTMLElement): Element | undefined {
  const g = el.parentElement?.closest(`[data-tip-group], ${ImplicitGroups}`);
  return g && (g as HTMLElement).dataset.tipGroup !== 'none' ? g : undefined;
}

/**
 * Tooltips for icon buttons: any element in `root` with `data-tip` (the text) gets one, placed by `data-tip-side`
 * (`left` for the rail and the canvas stack, `right`, `top` for the bottom of the canvas, `bottom` by default; to the
 * other side where there is no room), on hover or keyboard focus (never for an element in an `inert` part: hidden UI takes no pointer). One element is reused,
 * positioned in the viewport; buttons keep their `aria-label` for assistive technology (no native `title` as well).
 * `data-tip-overflow` (no text) shows the element's own text, only while it (or a `data-tip-part` in it) is cut off (a
 * long label, faded at its end), whole: wrapped as every tip (a title too: wrapped at the tip's width, never cut); never over a native `title` the
 * element has, or that an element between the pointer and it has. A titled element's own words (`data-tip-part` inside
 * a `data-tip`: a toolbar button's caption) are said whole with its title only while cut, never a word twice
 * (`titleWithCut`: the title alone when it says them, else the words, " · ", the title when it adds to them).
 * `data-tip-row` (a list or tree row) shows its parts' text (`data-tip-part`: the label, then the description, muted,
 * joined by " · ") while one is cut off, from a pointer over a part or the keyboard's focus on the row: a card beside
 * the row, outside its panel (the closest `data-tip-edge`, else `role="tabpanel"`) and clear of its edge, at the row's
 * height and its parts' sizes and weights, its text level with the row's. Its side: the edge's `data-tip-edge="left"`
 * or `"right"` if there is room there, else the side with more room (toward the content a panel sits beside); none
 * where neither has room (a card over the panel would cover the next rows).
 * Tooltip groups: once a tip is shown, the next anchor of the same group shows at once while the pointer stays in the
 * group (or within a short grace after it hides, the pointer having left it); another group's waits. A group is the
 * nearest ancestor with `data-tip-group` (`none` opts out), else a toolbar, menu, menubar, listbox, tree, tablist, grid
 * or list. The keyboard's focus always shows at once.
 * What comes under a resting pointer has no tip until the pointer moves, and a text field none unless Tab came to it (the
 * program's focus is not a question: input §1).
 * A layer inside another (on an element in the other's root) answers the pointer and the focus in it; the outer one
 * leaves those events, so one tip shows, the nearest layer's.
 * Called in a scope (its listeners are `on`'s: paused and released with it); returns the uninstall function.
 */
export function installTooltips(root: HTMLElement): () => void {
  const tip = document.createElement('div');
  tip.className = classes.tooltip;
  tip.setAttribute('role', 'tooltip');
  // In the top layer (a manual popover, as Select's floating options): its fixed position is the viewport's whatever
  // its ancestors are. Without it, a transformed, filtered or contained ancestor (a host's dialog, an animated panel, a
  // docs page's story frame) would be the box it is placed in, and the tip would land offset by that box.
  tip.setAttribute('popover', 'manual');
  tip.hidden = true;
  root.append(tip);
  const reveal = () => {
    tip.hidden = false;
    if (typeof tip.showPopover === 'function' && tip.isConnected && !tip.matches(':popover-open')) tip.showPopover();
  };
  const conceal = () => {
    // no write when hidden already: every key hides the tip, and a layer per root would write on each
    if (!tip.hidden) tip.hidden = true;
    if (typeof tip.hidePopover === 'function' && tip.matches(':popover-open')) tip.hidePopover();
  };

  const rest = inputRest();
  let target: HTMLElement | undefined;
  // Whether the pointer (not the keyboard focus) brought the tip: it then ends when the pointer is not over the anchor.
  let byPointer = false;
  // The group of the last tip shown, and when it hid (0 while shown): the next anchor of that group shows at once while
  // one is shown or within `GroupGraceMs` of it hiding.
  let shownGroup: Element | undefined;
  let hiddenAt = 0;
  // Whether the pointer has stayed in the group of the last tip shown since (a toolbar: its gaps, its separators): the
  // group stays warm, its next tip at once however long the pointer took.
  let inGroup = false;
  const handsOff = (el: HTMLElement) => {
    const g = groupOf(el);
    return !!g && g === shownGroup && (!tip.hidden || inGroup || Date.now() - hiddenAt <= GroupGraceMs);
  };
  // The anchor waiting for the show delay. Its timer is the scope's (dom §6): held while the scope is paused (hidden UI
  // shows no tip), dropped with it.
  let pending: HTMLElement | undefined;
  const timer = restartable(() => {
    const el = pending;
    pending = undefined;
    if (el) showNow(el);
  });
  // While one is shown: the anchor's size. A view closing or hiding takes its anchor out without a pointerout, and the
  // tip would stay; an anchor that is gone or has no size ends it (no listener per event, one observer on one element).
  const watch = observeResize(undefined, () => !usable(target) && hide());

  const place = (el: HTMLElement) => {
    const row = el.dataset.tipRow !== undefined;
    const title = el.dataset.tip;
    // A titled control's own words cut inside it (its parts): said whole with its title, while cut, never twice.
    const text = title === undefined || row ? title : titleWithCut(title, cutWords(el));
    if (row) fillRow(tip, el);
    else tip.textContent = text ?? shownWords(el);
    // A tip with no text (an empty `data-tip`, a row whose parts are empty) is no tooltip: it would be a role=tooltip
    // without a name (axe `aria-tooltip-name`), shown empty.
    if (!tip.textContent?.trim()) return hide();
    // A cut element's own text (`data-tip-overflow`) is shown whole: it wraps, never cut again (stage §2, whole on hover)
    tip.dataset.kind = row ? 'row' : title === undefined || text !== title ? 'overflow' : '';
    tip.style.paddingBlock = '';
    reveal();
    // A row's card on one line is the row's height, its text level with the row's; wrapped (a long text), it keeps its
    // own padding.
    if (row) {
      const line = Number.parseFloat(getComputedStyle(tip).lineHeight);
      const height = el.getBoundingClientRect().height;
      if (line > 0 && height > line) {
        tip.style.paddingBlock = `${(height - line) / 2}px`;
        if (tip.getBoundingClientRect().height > height + 0.5) tip.style.paddingBlock = '';
      }
    }
    const side = row ? 'beside' : (el.dataset.tipSide ?? 'bottom');
    const r = el.getBoundingClientRect();
    const t = tip.getBoundingClientRect();
    const gap = 8;
    let x: number;
    let y: number;
    let panel: DOMRect | undefined;
    if (side === 'beside') {
      // Outside the panel the row is in, clear of its edge: on the side it asks for if there is room, else the roomier.
      const host = el.closest<HTMLElement>('[data-tip-edge]') ?? el.closest<HTMLElement>('[role="tabpanel"]');
      const edge = host?.getBoundingClientRect() ?? r;
      panel = edge;
      const clear = 8;
      const left = edge.left - clear - t.width;
      const right = edge.right + clear;
      const fitsLeft = left >= 4;
      const fitsRight = right + t.width <= window.innerWidth - 4;
      const asked = host?.dataset.tipEdge;
      const roomLeft = edge.left;
      const roomRight = window.innerWidth - edge.right;
      x =
        asked === 'left' && fitsLeft
          ? left
          : asked === 'right' && fitsRight
            ? right
            : fitsLeft && (!fitsRight || roomLeft >= roomRight)
              ? left
              : right;
      y = r.top + (r.height - t.height) / 2;
    } else if (side === 'left' || side === 'right') {
      // Beside it; to the other side when there is no room (never pushed back over the element).
      const left = r.left - gap - t.width;
      const right = r.right + gap;
      x = side === 'left' ? (left >= 4 ? left : right) : right + t.width <= window.innerWidth - 4 ? right : left;
      y = r.top + (r.height - t.height) / 2;
    } else {
      // Below it (or above, `top`); to the other side when there is no room.
      const above = r.top - gap - t.height;
      const below = r.bottom + gap;
      const fitsBelow = below + t.height <= window.innerHeight - 4;
      y = side === 'top' ? (above >= 4 ? above : below) : fitsBelow || above < 4 ? below : above;
      x = r.left + (r.width - t.width) / 2;
    }
    x = Math.max(4, Math.min(x, window.innerWidth - t.width - 4));
    y = Math.max(4, Math.min(y, window.innerHeight - t.height - 4));
    // A card beside its panel never lies over it: with no room outside either edge there is no card (it would cover the
    // next rows).
    if (panel && x < panel.right && x + t.width > panel.left && panel !== r) return hide();
    tip.style.transform = `translate(${Math.round(x)}px, ${Math.round(y)}px)`;
    tip.dataset.side = side;
  };

  const hide = () => {
    timer.cancel();
    pending = undefined;
    watch?.disconnect();
    target = undefined;
    if (!tip.hidden) hiddenAt = Date.now();
    conceal();
  };

  const showNow = (el: HTMLElement) => {
    // The anchor may have gone while the pointer rested (a panel closed): no tip for what is not there.
    if (target !== el || !usable(el)) return hide();
    place(el);
    if (tip.hidden) return;
    shownGroup = groupOf(el);
    watch?.disconnect();
    watch?.observe(el);
  };

  const show = (el: HTMLElement, immediate: boolean, pointer: boolean) => {
    timer.cancel();
    pending = undefined;
    byPointer = pointer;
    // Its own text, only when cut off (by more than rounding: scrollWidth rounds a fractional width up, clientWidth
    // down, so text that fits can read 1 px over), and never over a title it has (the browser's own tip).
    if (el.dataset.tip === undefined && (el.hasAttribute('title') || !cutOff(el))) {
      target = undefined;
      conceal();
      return;
    }
    target = el;
    if (immediate) return showNow(el);
    // Another group's (or none's) tip waits: the one shown for the previous anchor ends now.
    if (!tip.hidden) {
      hiddenAt = Date.now();
      conceal();
    }
    pending = el;
    timer.start(ShowDelayMs);
  };

  const tipOf = (e: Event, focus = false) => {
    const at = e.target as Element | null;
    const el = at?.closest?.<HTMLElement>(Anchors) ?? undefined;
    // Hidden UI is inert (a panel behind a card, a folded section): no tip for it, whatever hit it.
    if (el?.closest('[inert]')) return undefined;
    // A row answers a pointer only over its text (not its chevron or its buttons), the keyboard's focus on the row itself
    // (the arrows in a list or a tree), not on a button in it.
    if (el?.dataset.tipRow !== undefined && (focus ? at !== el : !at?.closest('[data-tip-part]'))) return undefined;
    return el;
  };

  const onOver = (e: PointerEvent) => {
    if (!answer(e)) return;
    try {
      // A pointer event anywhere: a tip whose anchor was removed ends now (a connected check, nothing more).
      if (target && !target.isConnected) hide();
      const el = tipOf(e);
      if (!el) return;
      // A native title from the pointer's target up to the anchor (a summary's in a cut header): the browser's tip, not
      // a second one over it.
      if (titledBetween(e.target as Element, el)) return hide();
      if (el === target) return;
      // came under a resting pointer (input §1): what was here is gone or covered, whether or not this one's tip comes
      if (!rest.moved) hide();
      // warm by where the pointer was before this move (entering the group from outside is not staying in it)
      rest.over(el, () => show(el, handsOff(el), true));
    } finally {
      inGroup = !!shownGroup && shownGroup.contains(e.target as Node);
    }
  };
  const onOut = (e: PointerEvent) => {
    if (!answer(e)) return;
    if (shownGroup && !shownGroup.contains(e.relatedTarget as Node | null)) inGroup = false;
    const el = tipOf(e);
    if (el && !el.contains(e.relatedTarget as Node)) hide();
  };
  const onFocus = (e: FocusEvent) => {
    if (!answer(e)) return;
    const el = tipOf(e, true);
    if (!el?.matches(':focus-visible')) return;
    // a text field always matches it, whoever put the focus there
    if (editsText(eventTarget(e)) && rest.lastKey !== 'Tab') return;
    show(el, true, false);
  };

  const onMove = (e: PointerEvent) => {
    // The anchor went, or is no longer what is under the pointer (it was hidden, made inert, covered): the tip ends. A
    // contains check on the one anchor, only while a tip is pending or shown.
    if (target && (!target.isConnected || (byPointer && !target.contains(e.target as Node)))) hide();
  };
  // Scoped (dom/_spec §6): detached while the scope is paused, gone with it (or with the returned function).
  const offs = [
    on(root, 'pointerover', onOver),
    on(root, 'pointermove', onMove, { passive: true }),
    on(root, 'pointerout', onOut),
    on(root, 'focusin', onFocus),
    on(root, 'focusout', hide),
    on(root, 'pointerdown', hide),
    on(window, 'keydown', hide),
    on(window, 'scroll', hide, { capture: true }),
  ];
  return () => {
    hide();
    tip.remove();
    watch?.disconnect();
    for (const off of offs) off();
  };
}

/**
 * Whether the anchor can still carry a tip: in the document, rendered (not under a `display: none` or `hidden`), and not
 * in an inert part (a hidden panel).
 */
function usable(el: HTMLElement | undefined): el is HTMLElement {
  return !!el && el.isConnected && (el.checkVisibility?.() ?? true) && !el.closest('[inert]');
}

/** Whether an element from `at` up to `anchor` (both included) has a native `title`. */
function titledBetween(at: Element | null, anchor: HTMLElement): boolean {
  for (let n = at; n; n = n.parentElement) {
    if (n.hasAttribute('title')) return true;
    if (n === anchor) return false;
  }
  return false;
}

/** Cut off by more than rounding (scrollWidth rounds a fractional width up, clientWidth down: text that fits can read
 * 1 px over). */
const cut = (el: HTMLElement) => el.scrollWidth - el.clientWidth > 1;

/** An anchor's own parts (`data-tip-part`), not those of an anchor inside it. */
function partsOf(el: HTMLElement): HTMLElement[] {
  return [...el.querySelectorAll<HTMLElement>('[data-tip-part]')].filter((p) => p.closest(Anchors) === el);
}

/**
 * Whether the anchor's text is cut off: a row's, when one of its parts is; another's, when it or one of its parts is.
 */
function cutOff(el: HTMLElement): boolean {
  if (el.dataset.tipRow === undefined && cut(el)) return true;
  return partsOf(el).some(cut);
}

/** A titled anchor's words cut inside it (its parts, whole, joined by " · "); empty while none is cut. */
function cutWords(el: HTMLElement): string {
  const words: string[] = [];
  for (const part of partsOf(el)) {
    const text = shownWords(part).trim();
    if (text && cut(part)) words.push(text);
  }
  return words.join(' · ');
}

/**
 * An element's shown words: its text, a key drawn as a hint (`data-key-hint`, generated content: no text of its own,
 * styles §10) in its place, so a cut caption that is a key is said whole. Two child elements that touch are joined by a
 * space (styles §10, cut text); text beside an element runs on as written.
 */
function shownWords(el: Element): string {
  let out = '';
  let afterPart = false;
  for (const n of el.childNodes) {
    if (n.nodeType === 3) {
      const text = n.textContent ?? '';
      if (!text) continue;
      out += text;
      afterPart = false;
    } else if (n.nodeType === 1) {
      const words = (n as Element).getAttribute('data-key-hint') ?? shownWords(n as Element);
      if (!words) continue;
      // two parts that touch (a label and its words, each an element) read as two words, never run together
      if (afterPart && !/\s$/.test(out) && !/^\s/.test(words)) out += ' ';
      out += words;
      afterPart = true;
    }
  }
  return el.getAttribute('data-key-hint') ?? out;
}

/** The words of a text, by letters and digits, case aside. */
const wordsOf = (text: string) => new Set(text.toLocaleLowerCase().match(/[\p{L}\p{N}]+/gu) ?? []);

/**
 * A titled control's tip with its cut words, never saying one twice: the title alone when it has every word of them (it
 * says them, in its own way), the cut words alone when they have every word of the title, else the cut words, " · ",
 * the title.
 */
export function titleWithCut(title: string, words: string): string {
  if (!words) return title;
  const inTitle = wordsOf(title);
  const inWords = wordsOf(words);
  if ([...inWords].every((w) => inTitle.has(w))) return title;
  if ([...inTitle].every((w) => inWords.has(w))) return words;
  return `${words} · ${title}`;
}

/**
 * A row's tip: its parts' text joined by " · ", the first as it is, the rest muted, each in its part's size and weight.
 */
function fillRow(tip: HTMLElement, row: HTMLElement) {
  tip.textContent = '';
  let first = true;
  for (const part of partsOf(row)) {
    const text = part.textContent?.trim();
    if (!text) continue;
    const span = document.createElement('span');
    span.textContent = text;
    const font = getComputedStyle(part);
    span.style.fontSize = font.fontSize;
    span.style.fontWeight = font.fontWeight;
    if (!first) span.className = classes.muted;
    if (!first) tip.append(' · ');
    tip.append(span);
    first = false;
  }
}
