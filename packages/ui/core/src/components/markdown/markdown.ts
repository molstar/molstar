/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ReadonlyState } from '@molstar/core/reactive';
import { decodeHtmlEntities } from '@molstar/core/util/html-entities';
import { bind, getScope, onCleanup } from '../../dom/index.js';
import { ScrollArea } from '../scroll-area/scroll-area.js';
import { classes } from './_generated/markdown.module.css.js';

/**
 * What a host's link does, per event (markdown §2): a click (Enter, a tap), and the pointer or the focus entering and
 * leaving it (a highlight).
 */
export type MarkdownLinkEvent = 'click' | 'enter' | 'leave';

/**
 * A host's handler for one of its links. `hoverOnly`: it does nothing on a click (a highlight), so a tap on touch shows
 * its `enter` until the next press elsewhere (`leave`).
 */
export type MarkdownLinkHandler = ((event: MarkdownLinkEvent) => void) & { readonly hoverOnly?: boolean };

/**
 * A link that runs nothing here, drawn muted with its reason in its tooltip (markdown §2): `inert` (it names nothing
 * in this document: a step that is not there) or `blocked` (refused: not safe for a link, unknown).
 */
export interface MarkdownLinkState {
  readonly state: 'inert' | 'blocked';
  readonly reason: string;
}

/**
 * What the page that shows the markdown adds to it (an application's markdown extensions), so the renderer itself
 * knows no application: links it runs (`!command` links), images it resolves (an archive's files, inline commands such as a
 * color swatch), and media to show above the text (the audio player a command made).
 */
export interface MarkdownHost {
  /**
   * The host's handler for a link, when it is one of its own (a command); a link's state when it runs nothing here
   * (muted, its reason in its tooltip); otherwise (undefined) the renderer's own handling.
   */
  link?(href: string): MarkdownLinkHandler | MarkdownLinkState | undefined;
  /**
   * An image: its URL (or a promise of one, for a file read from an archive), an element to show in its place (an
   * inline command), or undefined for the renderer's own handling of `src` (`MarkdownProps.remoteImages`). A URL the
   * host gives is loaded as it is.
   */
  image?(src: string, alt: string): string | Promise<string | undefined> | Node | undefined;
  /** Shown above the text while set (one node, moved here from the last description that showed it). */
  media?: ReadonlyState<Node | null | undefined>;
}

export interface MarkdownProps {
  source: string;
  onLink?: (href: string) => void;
  host?: MarkdownHost;
  /**
   * The text's size (styles §2): `sm`, the UI's 12/16 (a description in a panel, the default), or `md`, reading text at
   * 14/20 (a help page, a long description).
   */
  size?: 'sm' | 'md';
  /**
   * Load images from any origin. Off by default: the text may come from anyone (a session, a file), and an image is a
   * request the reader did not choose (a tracker, an address leaked), so only `data:` images and the page's own origin
   * (relative URLs) load; another's is shown as a link to it, under its alt text.
   */
  remoteImages?: boolean;
  /**
   * An image's height at most (px; none: the text's width only): a taller one is shown that high at its aspect, a
   * click (or Enter) shows it whole and again bounded (markdown §3).
   */
  maxImageHeight?: number;
}

/**
 * A small, safe markdown renderer for descriptions (no HTML is parsed; everything becomes DOM nodes): headings,
 * paragraphs, lists, tables, fenced code, rules, **bold**, *italic*, `code`, images, [links](href) and [[button links]](href). Character
 * references (`&nbsp;`, `&#x2B05;`, `&amp;`) are the characters they name, as in CommonMark, except in code. A link the
 * host claims goes to it; `#key` and other non-web links go to `onLink`; web links open in a new tab. Images load from
 * `data:` and the page's origin only, unless the host resolves them or opts in (`remoteImages`).
 */
export function Markdown(props: MarkdownProps): HTMLElement {
  const root = document.createElement('div');
  root.className = classes.markdown;
  root.dataset.size = props.size ?? 'sm';
  const ctx: InlineContext = {
    onLink: props.onLink,
    host: props.host,
    remoteImages: !!props.remoteImages,
    ...(props.maxImageHeight ? { maxImageHeight: props.maxImageHeight } : {}),
  };
  const media = props.host?.media;
  if (media) {
    const slot = document.createElement('div');
    slot.className = classes.media;
    root.appendChild(slot);
    const show = (node: Node | null | undefined) => {
      slot.replaceChildren(...(node ? [node] : []));
      slot.hidden = !node;
    };
    // Outside a view (a test, a one-off render) the current node is shown once.
    if (getScope()) bind(media, show);
    else show(media.value);
  }
  const lines = props.source.split('\n');
  let list: HTMLUListElement | HTMLOListElement | undefined;
  let paragraph: HTMLParagraphElement | undefined;
  for (let i = 0; i < lines.length; i++) {
    const line = lines[i].trimEnd();
    const heading = /^(#{1,4})\s+(.*)$/.exec(line);
    const bullet = /^\s*[-*]\s+(.*)$/.exec(line);
    const numbered = /^\s*\d+\.\s+(.*)$/.exec(line);
    if (!line.trim()) {
      list = paragraph = undefined;
    } else if (/^\s*```/.test(line)) {
      list = paragraph = undefined;
      const code: string[] = [];
      for (i++; i < lines.length && !/^\s*```/.test(lines[i]); i++) code.push(lines[i]);
      const pre = document.createElement('pre');
      pre.appendChild(across(element('code', code.join('\n')), classes.code));
      root.appendChild(pre);
    } else if (isTableStart(lines, i)) {
      list = paragraph = undefined;
      i = table(root, lines, i, ctx) - 1;
    } else if (/^\s*([-*_])(\s*\1){2,}\s*$/.test(line)) {
      list = paragraph = undefined;
      root.appendChild(document.createElement('hr'));
    } else if (heading) {
      list = paragraph = undefined;
      const h = document.createElement(`h${Math.min(6, heading[1].length + 2)}`);
      inline(h, heading[2], ctx);
      root.appendChild(h);
    } else if (bullet || numbered) {
      paragraph = undefined;
      const tag = bullet ? 'UL' : 'OL';
      if (!list || list.tagName !== tag) {
        list = document.createElement(bullet ? 'ul' : 'ol');
        root.appendChild(list);
      }
      const li = document.createElement('li');
      inline(li, (bullet ?? numbered)![1], ctx);
      list.appendChild(li);
    } else {
      list = undefined;
      if (!paragraph) {
        paragraph = document.createElement('p');
        root.appendChild(paragraph);
      } else {
        paragraph.appendChild(document.createTextNode(' '));
      }
      inline(paragraph, line.trim(), ctx);
    }
  }
  return root;
}

/**
 * What is wider than the text (code, a table) scrolls across by itself (`ScrollArea`): its bar under it in a gutter of
 * its own, the wheel the page's. With no view around (a one-off render) nothing would end it: as it is.
 */
function across(el: HTMLElement, contentClass?: string): HTMLElement {
  if (getScope())
    return ScrollArea({ axis: 'x', chain: true, gutter: true, contentClass, children: el }) as HTMLElement;
  const box = document.createElement('div');
  if (contentClass) box.className = contentClass;
  box.appendChild(el);
  return box;
}

interface InlineContext {
  onLink?: (href: string) => void;
  host?: MarkdownHost;
  remoteImages: boolean;
  maxImageHeight?: number;
}

// GFM tables: a header row, a delimiter row (`|---|:-:|`: dashes per cell, at least one pipe, as many cells as the
// header), then rows until a line without a pipe. Without a pipe a line of dashes is a rule under a paragraph.
const TableSeparator = /^\s*\|?\s*:?-+:?\s*(\|\s*:?-+:?\s*)*\|?\s*$/;
const Pipe = /(?<!\\)\|/;

function isTableStart(lines: readonly string[], i: number): boolean {
  if (i + 1 >= lines.length) return false;
  const head = lines[i];
  const delimiter = lines[i + 1];
  return (
    Pipe.test(head) &&
    Pipe.test(delimiter) &&
    TableSeparator.test(delimiter) &&
    cells(head).length === cells(delimiter).length
  );
}

/** The cells of a table row: split on pipes that are not escaped, the outer ones dropped. */
function cells(line: string): string[] {
  let text = line.trim();
  if (text.startsWith('|')) text = text.slice(1);
  if (text.endsWith('|') && !text.endsWith('\\|')) text = text.slice(0, -1);
  return text.split(/(?<!\\)\|/).map((c) => c.trim().replace(/\\\|/g, '|'));
}

/** Renders the table at line `start`; returns the line after it. */
function table(root: HTMLElement, lines: readonly string[], start: number, ctx: InlineContext): number {
  const align = cells(lines[start + 1]).map((c) =>
    c.startsWith(':') && c.endsWith(':') ? 'center' : c.endsWith(':') ? 'right' : '',
  );
  const el = document.createElement('table');
  const row = (parent: HTMLElement, text: string, tag: 'th' | 'td') => {
    const tr = document.createElement('tr');
    const values = cells(text);
    for (let c = 0; c < align.length; c++) {
      const cell = document.createElement(tag);
      if (align[c]) cell.style.textAlign = align[c];
      inline(cell, values[c] ?? '', ctx);
      tr.appendChild(cell);
    }
    parent.appendChild(tr);
  };
  const head = document.createElement('thead');
  row(head, lines[start], 'th');
  el.appendChild(head);
  const body = document.createElement('tbody');
  let i = start + 2;
  for (; i < lines.length && lines[i].trim() && lines[i].includes('|'); i++) row(body, lines[i], 'td');
  if (body.childNodes.length) el.appendChild(body);
  // A wide table scrolls by itself, not the description.
  const wrap = document.createElement('div');
  wrap.className = classes.table;
  wrap.appendChild(across(el));
  root.appendChild(wrap);
  return i;
}

/**
 * A link's destination: no spaces, parentheses balanced (CommonMark), nested up to four deep (a MolScript query a story
 * encodes with `encodeURIComponent`, which leaves `(` and `)` as they are).
 */
const Destination = (() => {
  let d = '[^()\\s]';
  for (let i = 0; i < 4; i++) d = `(?:[^()\\s]|\\((?:${d})*\\))`;
  return `(${d}+)`;
})();

// `[[label]](href)` (a button-styled link, a story format's form) is tried before `[label](href)`.
const InlinePattern = new RegExp(
  [
    '\\*\\*([^*]+)\\*\\*',
    '\\*([^*]+)\\*',
    '`([^`]+)`',
    `!\\[([^\\]]*)\\]\\(${Destination}\\)`,
    `\\[\\[([^\\]]+)\\]\\]\\(${Destination}\\)`,
    `\\[([^\\]]+)\\]\\(${Destination}\\)`,
  ].join('|'),
  'g',
);

function inline(parent: Node, text: string, ctx: InlineContext) {
  let last = 0;
  // A fresh pattern per call: a link's text is rendered by a nested call.
  const pattern = new RegExp(InlinePattern.source, 'g');
  for (let m = pattern.exec(text); m; m = pattern.exec(text)) {
    if (m.index > last) parent.appendChild(document.createTextNode(decodeHtmlEntities(text.slice(last, m.index))));
    // Emphasis holds inline markdown of its own (a story's **[link](!command)**), as a link's text does.
    if (m[1] !== undefined) parent.appendChild(nested('strong', m[1], ctx));
    else if (m[2] !== undefined) parent.appendChild(nested('em', m[2], ctx));
    else if (m[3] !== undefined) parent.appendChild(element('code', m[3]));
    else if (m[5] !== undefined) parent.appendChild(image(m[5], decodeHtmlEntities(m[4]), ctx));
    else if (m[7] !== undefined) parent.appendChild(link(m[7], m[6], ctx, true));
    else parent.appendChild(link(m[9], m[8], ctx));
    last = m.index + m[0].length;
  }
  if (last < text.length) parent.appendChild(document.createTextNode(decodeHtmlEntities(text.slice(last))));
}

function link(href: string, text: string, ctx: InlineContext, button = false): HTMLElement {
  const own = ctx.host?.link?.(href);
  if (own && typeof own !== 'function') return mutedLink(text, own, ctx);
  const a = document.createElement('a');
  if (button) a.className = classes.button;
  inline(a, text, ctx);
  if (own) {
    hostLink(a, own);
    return a;
  }
  const web = /^https?:/i.test(href);
  a.href = href.startsWith('#') || web ? href : '#';
  if (web) {
    a.target = '_blank';
    a.rel = 'noopener noreferrer';
  } else {
    a.addEventListener('click', (e) => {
      e.preventDefault();
      ctx.onLink?.(href);
    });
  }
  return a;
}

/**
 * A host's link: a click (Enter on a link is one), the pointer's enter and leave, the focus's too (markdown §2); on
 * touch a tap is the click only, and a link that only highlights shows its enter until the next press elsewhere.
 */
function hostLink(a: HTMLAnchorElement, own: MarkdownLinkHandler) {
  a.href = '#';
  let over = false;
  let touch = false;
  const enter = () => {
    if (over) return;
    over = true;
    own('enter');
  };
  const leave = () => {
    if (!over) return;
    over = false;
    own('leave');
  };
  a.addEventListener('pointerdown', (e) => {
    touch = e.pointerType === 'touch';
  });
  a.addEventListener('click', (e) => {
    e.preventDefault();
    if (touch && own.hoverOnly) {
      touch = false;
      enter();
      // shown until the next press anywhere else
      const doc = a.ownerDocument;
      const away = (ev: Event) => {
        if (a.contains(ev.target as Node)) return;
        doc.removeEventListener('pointerdown', away, true);
        leave();
      };
      doc.addEventListener('pointerdown', away, true);
      return;
    }
    touch = false;
    own('click');
  });
  a.addEventListener('pointerenter', (e) => {
    if (e.pointerType !== 'touch') enter();
  });
  a.addEventListener('pointerleave', (e) => {
    if (e.pointerType !== 'touch') leave();
  });
  a.addEventListener('focus', enter);
  a.addEventListener('blur', leave);
  // A link removed under the pointer (the next page's text) gets no pointerleave: its highlight would stay.
  if (getScope()) onCleanup(leave);
}

/** A link that runs nothing here: its text muted, focusable, its reason its tooltip and description. */
function mutedLink(text: string, state: MarkdownLinkState, ctx: InlineContext): HTMLElement {
  const el = document.createElement('span');
  el.className = classes.muted;
  el.dataset.linkState = state.state;
  el.dataset.tip = state.reason;
  el.tabIndex = 0;
  el.setAttribute('aria-description', state.reason);
  inline(el, text, ctx);
  return el;
}

function image(src: string, alt: string, ctx: InlineContext): Node {
  const resolved = ctx.host?.image?.(src, alt);
  if (resolved instanceof Node) return resolved;
  if (resolved === undefined && !ctx.remoteImages && !isLocalImage(src)) return imageLink(src, alt);
  const img = document.createElement('img');
  img.alt = alt;
  if (ctx.maxImageHeight) bound(img, ctx.maxImageHeight);
  if (typeof resolved === 'string') img.src = resolved;
  else if (resolved) {
    // An archive's file: shown once it is read; nothing when it cannot be.
    img.hidden = true;
    resolved.then(
      (url) => {
        if (!url) return;
        img.src = url;
        img.hidden = false;
      },
      () => {},
    );
  } else img.src = src;
  return img;
}

/** An image at most `max` px high; a click or Enter shows it whole, and again bounded. */
function bound(img: HTMLImageElement, max: number) {
  img.style.setProperty('--md-image-max', `${max}px`);
  img.dataset.bounded = '';
  img.tabIndex = 0;
  img.setAttribute('role', 'button');
  img.setAttribute('aria-expanded', 'false');
  const toggle = () => {
    const whole = img.getAttribute('aria-expanded') !== 'true';
    img.setAttribute('aria-expanded', String(whole));
  };
  img.addEventListener('click', toggle);
  img.addEventListener('keydown', (e) => {
    if (e.key !== 'Enter' && e.key !== ' ') return;
    e.preventDefault();
    toggle();
  });
}

/** A `data:` image, or one from the page's own origin (a relative URL): loaded without the host's opt-in. */
function isLocalImage(src: string): boolean {
  if (/^data:image\//i.test(src)) return true;
  try {
    const url = new URL(src, document.baseURI);
    return /^(https?|blob):$/.test(url.protocol) && url.origin === new URL(document.baseURI).origin;
  } catch {
    return false;
  }
}

/** An image not loaded: its alt text (or its address), a link to it when it is on the web. */
function imageLink(src: string, alt: string): Node {
  const text = alt || src;
  if (!/^https?:/i.test(src)) return document.createTextNode(text);
  const a = document.createElement('a');
  a.href = src;
  a.target = '_blank';
  a.rel = 'noopener noreferrer';
  a.textContent = text;
  return a;
}

function nested(tag: 'strong' | 'em', text: string, ctx: InlineContext) {
  const el = document.createElement(tag);
  inline(el, text, ctx);
  return el;
}

function element(tag: string, text: string) {
  const el = document.createElement(tag);
  el.textContent = text;
  return el;
}
