/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import {
  deepActiveElement,
  DomHost,
  eventTarget,
  isEditable,
  isInside,
  on,
  onActive,
  onCleanup,
} from '../../dom/index.js';

// How an overlay (a popover, a select's options, a menu, a toolbar's menu, a context menu, a card) closes: one rule for
// all (shell §4, Escape), so layers opened from one another (a select in a popover, a submenu) agree on whose a press
// or a key is. Escape and a press outside close the topmost overlay wherever the focus is; closed from the keyboard
// with the focus in it, the focus goes back to what opened it.

/** Why a layer closed: a press outside it, or a key (Escape, Tab: from the keyboard). */
export type DismissReason = 'outside' | 'escape' | 'tab';

export interface DismissOptions {
  /** The layer's element: a press or a key in it is its own. A getter: a ref sets it after the call. */
  layer(): Element | undefined;
  /** What opened it (its button): a press on it is the button's (it toggles); Escape on it is the layer's. */
  anchor?: Element | (() => Element | undefined);
  /** Closes it. */
  close(reason: DismissReason): void;
  /**
   * Where the focus goes after Escape or Tab closed it while the focus was in it, so it never drops to the page.
   * Default: its anchor (what opened it); one that returns nothing leaves it to the caller (told by the reason). Tab
   * then moves on from there.
   */
  refocus?(reason: DismissReason): HTMLElement | undefined;
  /** Tab from inside it closes it (a menu, a list: its rows are no Tab stops); default false (a dialog keeps it). */
  tab?: boolean;
  /** Escape closes it (default true). */
  escape?: boolean;
  /** A press outside closes it (default true). */
  outside?: boolean;
  /**
   * The UI it belongs to (a viewer's root: its `.msui-root` or shadow host is found from it). Default: its anchor, else
   * its layer.
   */
  root?: Element;
  /**
   * Whether Escape pressed outside it and its anchor is its own. Default `ownsEscape`: wherever the focus is in its own
   * UI (the canvas, a panel; on nothing, with the pointer over that UI), not in a text field or on another surface that
   * keeps its own (a window or a dialog it was not opened from).
   */
  ownsKey?(e: KeyboardEvent): boolean;
}

interface Layer {
  readonly options: DismissOptions;
  active: boolean;
}

/**
 * A focused view that uses Escape itself (a box being drawn, a field mid-edit) claims it: while the focus is in an
 * element marked `data-msui-escape="own"`, no layer takes Escape; the view's own handler does, and the next Escape (the
 * mark gone) closes the layer. Why: the innermost thing is the view's, not the card it sits in.
 */
export const EscapeClaim = 'data-msui-escape';

function claimedEscape(e: KeyboardEvent): boolean {
  return pathFind(e, (n) => n.getAttribute(EscapeClaim) === 'own') !== undefined;
}

/** The open layers, in the order they opened: the last is the innermost. */
const layers: Layer[] = [];
/** Keys already taken by a layer: every layer listens, one acts. */
const taken = new WeakSet<Event>();

function anchorOf(layer: Layer): Element | undefined {
  const a = layer.options.anchor;
  return typeof a === 'function' ? a() : a;
}

/**
 * Whether the event happened in `el` and not in a floating layer inside it (a top-layer `[popover]` between the target
 * and `el`: a select's options opened from a panel, registered as a layer or not).
 */
function inOwn(e: Event, el: Element | undefined): boolean {
  if (!el) return false;
  const path = typeof e.composedPath === 'function' ? e.composedPath() : [];
  if (!path.length) return el.contains(e.target as Node);
  for (const n of path) {
    if (n === el) return true;
    if (n instanceof Element && n.hasAttribute('popover') && !n.contains(el)) return false;
  }
  return false;
}

/**
 * The surfaces that keep their own Escape: a window, a dialog (a popover is one, the command menu another, a native
 * `<dialog>`), a floating layer (`[popover]`: another overlay's, or a list a control floats on its own).
 */
const Surface = '[data-window], [role="dialog"], [role="alertdialog"], dialog, [popover]';

/** The first element on the event's composed path (from its target out, across shadow roots) that `test` accepts. */
function pathFind(e: Event, test: (el: Element) => boolean): Element | undefined {
  for (const n of e.composedPath()) if (n instanceof Element && test(n)) return n;
  return undefined;
}

/** Whether `inner` is `outer` or inside it, across shadow roots (a host contains what its shadow holds). */
function containsComposed(outer: Element, inner: Element | undefined): boolean {
  for (let n: Node | null | undefined = inner; n; ) {
    if (n === outer) return true;
    const up: Node | null = n.parentNode;
    n = typeof ShadowRoot !== 'undefined' && up instanceof ShadowRoot ? up.host : up;
  }
  return false;
}

/**
 * Whether the key comes from what keeps its own Escape: a text field (it may clear itself; viewer › Command menu, Escape's one order: what has the
 * focus first), or a surface the layer was not opened from (a window, another dialog or floating layer), found along the
 * composed path (a shadow root's too). A layer opened from a dialog (a select in a popover) still takes the Escape from
 * it.
 */
export function onOtherSurface(e: Event, opener: Element | undefined): boolean {
  if (isEditable(eventTarget(e))) return true;
  const surface = pathFind(e, (n) => n.matches(Surface));
  return !!surface && !(opener && containsComposed(surface, opener));
}

/** The UI root `el` is in: its shadow root's host, else its `.msui-root`; none outside any. */
function uiRootOf(el: Element | undefined): Element | undefined {
  if (!el) return undefined;
  const node = el.getRootNode();
  if (typeof ShadowRoot !== 'undefined' && node instanceof ShadowRoot) return node.host;
  return el.closest('.msui-root') ?? undefined;
}

/**
 * Whether a key is the UI's that `el` is in (EC-240: only the focused viewer reacts): the focus is in that UI (its shadow
 * host, or the UI root it is in); or nothing on the page has the focus (a press on a canvas leaves it on the body) and
 * the pointer is over it, or over no UI at all. Outside any UI root, every key is.
 */
export function inOwnUi(el: Element | undefined, e: Event): boolean {
  const host = uiRootOf(el);
  if (!host) return true;
  if (isInside(e, host)) return true;
  // the key's own target (where the focus was when it was pressed): the page's body, or nothing, is no UI's
  const doc = host.ownerDocument;
  const t = eventTarget(e);
  if (t && t !== doc && t !== doc.body && t !== doc.documentElement && t !== doc.defaultView) return false;
  return host.matches(':hover') || !doc.querySelector('.msui-root:hover');
}

/**
 * The default Escape rule (shell §4): the key is the layer's from anywhere in its own UI, not from a text field nor
 * from another surface it was not opened from. `opener`: what opened it (its anchor, else the layer); `root`: the UI.
 */
export function ownsEscape(e: KeyboardEvent, opener: Element | undefined, root: Element | undefined = opener): boolean {
  return inOwnUi(root, e) && !onOtherSurface(e, opener);
}

/** Whether the key is the layer's: in it, on its anchor (Escape), or (Escape) one it owns from outside. */
function claims(layer: Layer, e: KeyboardEvent): boolean {
  if (inOwn(e, layer.options.layer())) return true;
  if (e.key === 'Tab') return false;
  const anchor = anchorOf(layer);
  if (isInside(e, anchor)) return true;
  if (layer.options.ownsKey) return layer.options.ownsKey(e);
  const opener = anchor ?? layer.options.layer();
  return ownsEscape(e, opener, layer.options.root ?? opener);
}

/** Whether the layer's element was set and is no longer in a document. */
function isGone(layer: Layer): boolean {
  const el = layer.options.layer();
  return !!el && !el.isConnected;
}

/** The layer a key closes: the innermost open one that takes that key and claims it. */
function ownerOf(e: KeyboardEvent): Layer | undefined {
  const tab = e.key === 'Tab';
  for (let i = layers.length - 1; i >= 0; i--) {
    const layer = layers[i];
    // Its element is out of the document (removed without its close, or not yet attached): it claims nothing, the key
    // goes on. Skipped, not dropped: an element re-attached takes its keys again; closing it stays its owner's.
    if (isGone(layer)) continue;
    if (!layer.active) continue;
    if (tab ? !layer.options.tab : layer.options.escape === false) continue;
    if (claims(layer, e)) return layer;
  }
  return undefined;
}

/**
 * Whether a press outside `self` is in a layer opened after it (its select's options, its submenu, a context menu over
 * it), or in a floating layer (`[popover]`) that is no layer of this registry (a list a control floats on its own):
 * that layer's, not a press outside. A press in a layer opened before it is outside.
 */
function inLaterLayer(e: Event, self: Layer): boolean {
  const at = layers.indexOf(self);
  for (let i = at + 1; i > 0 && i < layers.length; i++) {
    if (isInside(e, layers[i].options.layer())) return true;
  }
  const own = self.options.layer();
  const path = typeof e.composedPath === 'function' ? e.composedPath() : [];
  for (const n of path) {
    if (!(n instanceof Element) || !n.hasAttribute('popover') || (own && n.contains(own))) continue;
    if (!layers.some((l) => n.contains(l.options.layer() ?? null))) return true;
  }
  return false;
}

/**
 * Closes an overlay on a press outside it and its anchor (a press in a layer opened after it, nested in it, is that
 * layer's), on Escape wherever the focus is (not on another surface: `ownsKey`) and, with `tab`, on Tab from inside it.
 * Layers nest: a key goes to the innermost open layer that claims it, so Escape in a select's options closes them and
 * not the popover they are in. A keyboard close moves the focus to `refocus()` (default: the anchor) when the focus was
 * in the layer (or lost). In a scope: its listeners are `on`'s (paused with
 * it), the layer leaves the stack with it.
 */
export function dismissable(options: DismissOptions): void {
  const self: Layer = { options, active: true };
  layers.push(self);
  onCleanup(() => {
    const i = layers.indexOf(self);
    if (i >= 0) layers.splice(i, 1);
  });
  onActive((active) => {
    self.active = active;
  });

  const onKey = (e: KeyboardEvent) => {
    // a key that ends an IME composition is the composition's
    if ((e.key !== 'Escape' && e.key !== 'Tab') || e.isComposing || e.defaultPrevented || taken.has(e)) return;
    if (e.key === 'Escape' && claimedEscape(e)) return;
    if (ownerOf(e) !== self) return;
    taken.add(e);
    const el = options.layer();
    const reason: DismissReason = e.key === 'Escape' ? 'escape' : 'tab';
    // Escape is this layer's alone (not also the dialog it is in); Tab goes on, from where the focus is put back.
    if (reason === 'escape') {
      e.preventDefault();
      e.stopPropagation();
    }
    const before = deepActiveElement();
    const hadFocus = !before || !!el?.contains(before);
    options.close(reason);
    if (!hadFocus) return;
    const now = deepActiveElement();
    if (now && !el?.contains(now)) return;
    (options.refocus ? options.refocus(reason) : defaultRefocus(anchorOf(self)))?.focus({ preventScroll: true });
  };

  const onDown = (e: PointerEvent) => {
    if (options.outside === false || !self.active) return;
    if (isInside(e, options.layer()) || isInside(e, anchorOf(self))) return;
    if (inLaterLayer(e, self)) return;
    options.close('outside');
    if (options.tab) spend();
  };

  on(document, 'keydown', onKey, { capture: true });
  on(document, 'pointerdown', onDown, { capture: true });
}

/** The press down now, or let go a moment ago, closed a menu: its end. */
let closing: AbortController | undefined;

/** How long after its release a press's click may come (ms): a touch's comes in a later task. */
const ClickMs = 500;

/** Remembers that the press now closed a menu, until its click has come or could not. */
function spend(): void {
  if (closing) return;
  const off = new AbortController();
  closing = off;
  const end = () => {
    off.abort();
    if (closing === off) closing = undefined;
  };
  const hear = (type: string, fn: () => void) =>
    window.addEventListener(type, fn, { capture: true, signal: off.signal });
  // this press is past the window by now: the next one is another
  hear('pointerdown', end);
  hear('pointercancel', end);
  hear('pointerup', () => DomHost.setTimeout(end, ClickMs));
}

/**
 * Whether the click now is of a press that closed a menu or a list (popover §4): a surface that draws what it is clicked
 * on (a canvas) asks before its click does anything.
 */
export function pressClosedMenu(): boolean {
  return closing !== undefined;
}

/** What opened a layer takes the focus back, when it can (an element that is still in the document). */
function defaultRefocus(anchor: Element | undefined): HTMLElement | undefined {
  return anchor instanceof HTMLElement && anchor.isConnected ? anchor : undefined;
}

/** Moves the focus to `target` when it is in `layer` or lost (a pick closed the layer that had it). */
export function refocusFrom(layer: Element | undefined, target: HTMLElement | undefined): void {
  const now = deepActiveElement();
  if (now && !layer?.contains(now)) return;
  target?.focus({ preventScroll: true });
}
