/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What is under the pointer, said beside it (viewer › Hosts › The canvas alone, Tooltip): plain elements, for a page has
// no @molstar/ui. In the browser's top layer (a popover), so that a small picture or a turned slide never cuts it.

import {
  codedError,
  type HoverEvent,
  type Place,
  type PlaceComponent,
  type StructPlugin,
} from '@molstar/struct-plugin';
import type { Tooltip, TooltipEvent } from '@molstar/struct-plugin/mvs';

export type { Tooltip, TooltipEvent };

/** From the pointer, px. */
const Offset = 14;
const Edge = 8;

/** Every rule at no weight (`:where`), so any of the page's own on `[data-molstar-tooltip]` is over it. */
const Css = `:where([data-molstar-tooltip]) {
  position: fixed; inset: auto; left: 0; top: 0; margin: 0; padding: 7px 10px; border: 0; border-radius: var(--msui-radius-md, 7px);
  max-width: min(320px, calc(100vw - 16px)); width: max-content; box-sizing: border-box; overflow: hidden;
  background: rgb(24 27 33 / 0.94); color: #f4f5f7; box-shadow: 0 0 0 1px rgb(255 255 255 / 0.14), 0 1px 2px rgb(0 0 0 / 0.24), 0 6px 20px rgb(0 0 0 / 0.2);
  font-size: 13px; line-height: 1.4; font-weight: 400; letter-spacing: normal; text-align: start; text-transform: none;
  overflow-wrap: anywhere; pointer-events: none; z-index: 2147483000;
}
:where([data-molstar-tooltip] > [data-line]) { display: block; font-size: 12px; opacity: 0.86; }
:where([data-molstar-tooltip] > [data-line='title']) { font-size: 13px; opacity: 1; font-weight: 600; }
:where([data-molstar-tooltip] > [data-line='muted']) { opacity: 0.62; }
:where([data-molstar-tooltip] small) { font-size: 0.92em; font-weight: 400; opacity: 0.86; }
:where([data-molstar-tooltip] b) { font-weight: 600; }`;

const Styled = new WeakSet<object>();
function addStyle(at: Node): void {
  const root = at as Document | ShadowRoot;
  if (Styled.has(root) || !root.adoptedStyleSheets || typeof CSSStyleSheet !== 'function') return;
  Styled.add(root);
  try {
    const sheet = new CSSStyleSheet();
    // (in a layer once more: `@molstar/ui`'s reset takes an element back to its layers, `revert-layer`, where it would
    // else find the browser's black)
    sheet.replaceSync(`@layer molstar-tooltip {\n${Css}\n}\n${Css}`);
    // (first: a page's own of the same kind come after)
    root.adoptedStyleSheets = [sheet, ...root.adoptedStyleSheets];
  } catch {
    // (a browser with no sheets of this kind shows it plain)
  }
}

const Inline = /<(\/?)(b|strong|i|em|sub|sup|small|br)\s*\/?>/gi;
const Entities: Readonly<Record<string, string>> = { amp: '&', lt: '<', gt: '>', quot: '"', '#39': "'" };
const plain = (text: string) => text.replace(/&(amp|lt|gt|quot|#39);/g, (_, name: string) => Entities[name]);

/** A line of inline tags as elements: those tags alone, everything else is text. */
function runsOf(html: string): Node[] {
  const top = document.createDocumentFragment();
  let into: Node = top;
  let from = 0;
  for (const m of html.matchAll(Inline)) {
    if (m.index > from) into.appendChild(document.createTextNode(plain(html.slice(from, m.index))));
    from = m.index + m[0].length;
    const tag = m[2].toLowerCase();
    if (tag === 'br') into.appendChild(document.createElement('br'));
    else if (!m[1]) into = into.appendChild(document.createElement(tag));
    else if (into !== top) into = into.parentNode!;
  }
  if (from < html.length) into.appendChild(document.createTextNode(plain(html.slice(from))));
  return [...top.childNodes];
}

function lineOf(kind: 'title' | 'muted' | '', content: readonly Node[]): HTMLElement {
  const el = document.createElement('span');
  el.dataset.line = kind;
  el.append(...content);
  return el;
}

/** What Mol* says of it: the registry's lines, what a page or a document added before the entry's own. */
function standard(plugin: StructPlugin): Node[] {
  const lines = [...(plugin.models.hover.current.value?.lines ?? [])];
  lines.sort((a, b) => Number(a.tone === 'muted') - Number(b.tone === 'muted'));
  return lines.map(({ text, format, tone }, i) =>
    lineOf(i === 0 ? 'title' : tone === 'muted' ? 'muted' : '', format === 'html' ? runsOf(text) : [new Text(text)]),
  );
}

/** What the page's function gave: its text a line each, or its own element. */
function given(value: ReturnType<Exclude<Tooltip, boolean>>): Node[] {
  if (value === null || value === undefined || value === false || value === '') return [];
  if (typeof value === 'object' && 'nodeType' in value) return [value];
  return String(value)
    .split('\n')
    .map((text, i) => lineOf(i === 0 ? 'title' : '', [new Text(text)]));
}

const eventOf = (e: HoverEvent): TooltipEvent => {
  const place = e.place() as { at: Place; component: PlaceComponent } | undefined;
  return { at: place?.at, component: place?.component, label: e.label };
};

/** Throws, with the line to write, at what is no tooltip. */
export function checkTooltip(value: unknown): void {
  if (value === undefined || typeof value === 'boolean' || typeof value === 'function') return;
  throw codedError(
    'struct.param.invalid',
    "tooltip is true, false or a function of what is under the pointer: tooltip: (e) => e.at?.residue === 175 ? 'R175H' : e.label",
  );
}

export interface CanvasTooltip {
  /** What it says from now on. */
  set(how: Tooltip): void;
  end(): void;
}

/** The tooltip of `element`'s picture; none where the plugin has no hover. */
export function canvasTooltip(element: HTMLElement, plugin: StructPlugin, first: Tooltip): CanvasTooltip | undefined {
  if (!('hover' in plugin.models)) return undefined;
  let how = first;
  let box: HTMLElement | undefined;
  let isShown = false;
  let hasContent = false;
  let isIn = false;
  let [x, y] = [0, 0];

  const place = () => {
    const { offsetWidth: w, offsetHeight: h } = box!;
    const { clientWidth, clientHeight } = document.documentElement;
    const left = x + Offset + w > clientWidth - Edge ? x - Offset - w : x + Offset;
    const top = y + Offset + h > clientHeight - Edge ? y - Offset - h : y + Offset;
    box!.style.left = `${Math.max(Edge, left)}px`;
    box!.style.top = `${Math.max(Edge, top)}px`;
  };
  const show = () => {
    const isWanted = hasContent && isIn;
    if (isWanted !== isShown && box) {
      isShown = isWanted;
      // (`display` too: a browser without popovers)
      box.style.display = isWanted ? '' : 'none';
      if (box.isConnected) box[isWanted ? 'showPopover' : 'hidePopover']?.();
    }
    if (isShown) place();
  };
  const say = (nodes: readonly Node[]) => {
    hasContent = nodes.length > 0;
    if (hasContent) {
      if (!box) {
        box = document.createElement('div');
        box.dataset.molstarTooltip = '';
        // (what the pointer alone finds: a reader of the page has the picture's name)
        box.setAttribute('role', 'tooltip');
        box.setAttribute('aria-hidden', 'true');
        box.popover = 'manual';
        box.style.display = 'none';
        addStyle(element.getRootNode());
        element.append(box);
      }
      box.replaceChildren(...nodes);
    }
    show();
  };

  const off = plugin.on('hover', (e) => {
    if (e.surface !== 'canvas') return;
    if (how === false || !e.label) return say([]);
    if (how === true) return say(standard(plugin));
    try {
      say(given(how(eventOf(e))));
    } catch (error) {
      say([]);
      // the page's own fault, for its console
      reportError(error);
    }
  });
  // a finger covers what it points at, and a press turns the picture
  const moved = (e: PointerEvent) => {
    [x, y] = [e.clientX, e.clientY];
    isIn = e.pointerType !== 'touch' && !e.buttons;
    if (box) show();
  };
  const left = () => {
    isIn = false;
    if (box) show();
  };
  const options = { capture: true, passive: true };
  for (const name of ['pointermove', 'pointerdown', 'pointerup'] as const)
    element.addEventListener(name, moved, options);
  element.addEventListener('pointerleave', left);
  return {
    set(next) {
      how = next;
      say([]);
    },
    end() {
      off();
      for (const name of ['pointermove', 'pointerdown', 'pointerup'] as const)
        element.removeEventListener(name, moved, options);
      element.removeEventListener('pointerleave', left);
      box?.remove();
      box = undefined;
    },
  };
}
