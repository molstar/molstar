/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { isObservable, type ReadonlyState } from '@molstar/core/reactive';
import { decodeHtmlEntities } from '@molstar/core/util/html-entities';
import { bind, getScope, observeIntersection, onCleanup, runInScope } from '../../dom/index.js';
import { ScrollArea } from '../scroll-area/scroll-area.js';
import { classes } from './_generated/markdown.module.css.js';
import { type Mark, marksOf } from './marks.js';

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
 * An image the host reads itself: asked for as it comes near the view, once; `signal` ends it with the text. Its
 * address; a rejection, or none: a link to it, the error's message its tooltip.
 */
export interface MarkdownImage {
  read(signal: AbortSignal): Promise<string | undefined>;
}

/**
 * What the page that shows the markdown adds to it (an application's markdown extensions), so the renderer itself
 * knows no application: links it runs (`!command` links), images it resolves (an archive's files, inline commands such as a
 * color swatch), and media to show above the text (the audio player a command made).
 */
export interface MarkdownHost {
  /**
   * The host's handler for a link, when it is one of its own (a command); a link's state when it runs nothing here
   * (muted, its reason in its tooltip); otherwise (undefined) the renderer's own handling. A state: the link is drawn
   * by what it is now (what it names is still on its way).
   */
  link?(
    href: string,
  ): MarkdownLinkHandler | MarkdownLinkState | ReadonlyState<MarkdownLinkHandler | MarkdownLinkState> | undefined;
  /**
   * An image: its URL (or a promise of one), one to read as it comes near the view (`MarkdownImage`: a text may name
   * hundreds), an element to show in its place (an inline command), or undefined for the renderer's own handling of
   * `src` (`MarkdownProps.remoteImages`). A URL the host gives is loaded as it is. A promise that rejects, or gives
   * nothing: a link to it, the error's message its tooltip.
   */
  image?(src: string, alt: string): string | Promise<string | undefined> | MarkdownImage | Node | undefined;
  /** Shown above the text while set (one node, moved here from the last description that showed it). */
  media?: ReadonlyState<Node | null | undefined>;
}

export interface MarkdownProps {
  source: string;
  onLink?: (href: string) => void;
  host?: MarkdownHost;
  /**
   * The text's size (styles §2): `sm`, the UI's 12/16 (a description in a panel, the default); `md`, reading text at
   * 14/20 (a help page, a long description); `lg`, 16/24 with headings at 20/28 (a page made for reading).
   */
  size?: 'sm' | 'md' | 'lg';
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
 * paragraphs, lists, tables, fenced code, rules, **bold**, *italic*, `code`, images, [links](href), [[button links]](href)
 * and addresses on the web written as they are. Character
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
  // (each line is read by comparisons, never a pattern that could go back over it: the text may be anyone's)
  const lines = props.source.split('\n');
  let list: HTMLUListElement | HTMLOListElement | undefined;
  // a paragraph's lines are one text: emphasis and a link's words go on from line to line (markdown §1)
  let paragraph: { readonly el: HTMLElement; text: string } | undefined;
  const endParagraph = () => {
    if (paragraph) inline(paragraph.el, paragraph.text.trimEnd(), ctx);
    paragraph = undefined;
  };
  for (let i = 0; i < lines.length; i++) {
    const line = lines[i].trimEnd();
    const body = line.trimStart();
    const heading = /^#{1,4}(?=\s)/.exec(line)?.[0];
    const item = /^(?:[-*]|\d+\.)(?=\s)/.exec(body)?.[0];
    if (!body) {
      list = undefined;
      endParagraph();
    } else if (body.startsWith('```')) {
      list = undefined;
      endParagraph();
      const code: string[] = [];
      for (i++; i < lines.length && !lines[i].trimStart().startsWith('```'); i++) code.push(lines[i]);
      const pre = document.createElement('pre');
      pre.appendChild(across(element('code', code.join('\n')), classes.code));
      root.appendChild(pre);
    } else if (isTableStart(lines, i)) {
      list = undefined;
      endParagraph();
      i = table(root, lines, i, ctx) - 1;
    } else if (isRule(body)) {
      list = undefined;
      endParagraph();
      root.appendChild(document.createElement('hr'));
    } else if (heading) {
      list = undefined;
      endParagraph();
      const h = document.createElement(`h${Math.min(6, heading.length + 2)}`);
      inline(h, line.slice(heading.length).trimStart(), ctx);
      root.appendChild(h);
    } else if (item) {
      endParagraph();
      const tag = item.length === 1 ? 'ul' : 'ol';
      if (!list || list.localName !== tag) {
        list = document.createElement(tag);
        root.appendChild(list);
      }
      const li = document.createElement('li');
      inline(li, body.slice(item.length).trimStart(), ctx);
      list.appendChild(li);
    } else {
      list = undefined;
      if (!paragraph) {
        paragraph = { el: document.createElement('p'), text: '' };
        root.appendChild(paragraph.el);
      }
      const isEscaped = body.endsWith('\\');
      const isBreak = isEscaped || lines[i].endsWith('  ') || lines[i].endsWith('  \r');
      paragraph.text += `${isEscaped ? body.slice(0, -1) : body}${isBreak ? HardBreak : ' '}`;
    }
  }
  endParagraph();
  return root;
}

/** A rule: three or more of one of `-`, `*` and `_`, and nothing else but spaces. */
function isRule(body: string): boolean {
  const mark = body[0];
  if (mark !== '-' && mark !== '*' && mark !== '_') return false;
  let n = 0;
  for (const c of body) {
    if (c === mark) n++;
    else if (c.trim()) return false;
  }
  return n > 2;
}

/** A line that ends in two spaces or a backslash breaks there (CommonMark): the mark between a paragraph's lines. */
const HardBreak = '\n';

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
  /** Inside a link's words, where an address is text. */
  isLink?: boolean;
  maxImageHeight?: number;
}

// GFM tables: a header row, a delimiter row (`|---|:-:|`: dashes per cell, at least one pipe, as many cells as the
// header), then rows until a line without a pipe. Without a pipe a line of dashes is a rule under a paragraph.
const Delimiter = /^:?-+:?$/;
const Pipe = /(?<!\\)\|/;

function isTableStart(lines: readonly string[], i: number): boolean {
  if (i + 1 >= lines.length) return false;
  const head = lines[i];
  const delimiter = lines[i + 1];
  if (!Pipe.test(head) || !Pipe.test(delimiter)) return false;
  const values = cells(delimiter);
  return values.every((c) => Delimiter.test(c)) && cells(head).length === values.length;
}

/** The empty cells a table's short rows are filled with, at most; past them one cell stands for a row's missing ones. */
const MaxFilled = 10_000;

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
  let spare = MaxFilled;
  const row = (parent: HTMLElement, text: string, tag: 'th' | 'td') => {
    const tr = document.createElement('tr');
    const values = cells(text);
    const missing = align.length - values.length;
    if (missing > 0) spare -= missing;
    const isFilled = missing <= 0 || spare >= 0;
    for (let c = 0; c < (isFilled ? align.length : values.length + 1); c++) {
      const cell = document.createElement(tag);
      if (c === values.length && !isFilled) cell.colSpan = missing;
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

function inline(parent: Node, text: string, ctx: InlineContext) {
  let last = 0;
  for (const m of marksOf(text, ctx.isLink)) {
    if (m.start > last) plain(parent, text.slice(last, m.start));
    parent.appendChild(drawn(m, ctx));
    last = m.end;
  }
  if (last < text.length) plain(parent, text.slice(last));
}

function drawn(m: Mark, ctx: InlineContext): Node {
  switch (m.kind) {
    // Emphasis holds inline markdown of its own (a story's **[link](!command)**), as a link's text does.
    case 'strong':
    case 'em':
      return nested(m.kind, m.text, ctx);
    case 'code':
      return element('code', m.text.replaceAll(HardBreak, ' '));
    case 'image':
      return image(m.href, decodeHtmlEntities(m.text), ctx);
    case 'address':
      return link(decodeHtmlEntities(m.href), m.text, ctx);
    default:
      return link(m.href, m.text, ctx, m.kind === 'button');
  }
}

/** Text without marks: its character references read, its hard breaks drawn. */
function plain(parent: Node, text: string) {
  text.split(HardBreak).forEach((line, i) => {
    if (i) parent.appendChild(document.createElement('br'));
    if (line) parent.appendChild(document.createTextNode(decodeHtmlEntities(line)));
  });
}

function link(href: string, text: string, ctx: InlineContext, button = false): HTMLElement {
  const own = ctx.host?.link?.(href);
  if (!isObservable(own)) return answeredLink(own, href, text, ctx, button);
  const scope = getScope();
  // Outside a view (a test, a one-off render): as it is now.
  if (!scope) return answeredLink(own.value, href, text, ctx, button);
  let el: HTMLElement | undefined;
  bind(own, (answer) => {
    const next = runInScope(scope, () => answeredLink(answer, href, text, ctx, button));
    const isFocused = !!el && (el.getRootNode() as Document | ShadowRoot).activeElement === el;
    el?.replaceWith(next);
    if (isFocused) next.focus({ preventScroll: true });
    el = next;
  });
  return el!;
}

/** A link by its host's answer; none: the renderer's own. */
function answeredLink(
  own: MarkdownLinkHandler | MarkdownLinkState | undefined,
  href: string,
  text: string,
  ctx: InlineContext,
  button: boolean,
): HTMLElement {
  if (own && typeof own !== 'function') return mutedLink(text, own, ctx);
  const a = document.createElement('a');
  if (button) a.className = classes.button;
  inline(a, text, { ...ctx, isLink: true });
  if (own) {
    hostLink(a, own);
    return a;
  }
  const web = /^https?:/i.test(href);
  a.href = href.startsWith('#') || web ? href : '#';
  if (web) {
    a.target = '_blank';
    a.rel = 'noopener noreferrer';
    // its words may name another place than its address
    if (a.textContent !== href) a.dataset.tip = href;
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

/** `why` as what is under the pointer, the focus and a screen reader says. */
function explained(el: HTMLElement, why: string) {
  el.dataset.tip = why;
  el.tabIndex = 0;
  el.setAttribute('aria-description', why);
}

/** A link that runs nothing here: its text muted, focusable, its reason its tooltip and description. */
function mutedLink(text: string, state: MarkdownLinkState, ctx: InlineContext): HTMLElement {
  const el = document.createElement('span');
  el.className = classes.muted;
  el.dataset.linkState = state.state;
  explained(el, state.reason);
  inline(el, text, { ...ctx, isLink: true });
  return el;
}

function image(src: string, alt: string, ctx: InlineContext): Node {
  const resolved = ctx.host?.image?.(src, alt);
  if (resolved instanceof Node) return resolved;
  if (resolved === undefined && !ctx.remoteImages && !isLocalImage(src)) return imageLink(src, alt, '', ctx);
  const img = document.createElement('img');
  img.alt = alt;
  // the text may be anyone's: the image's server is not told the page, and is asked as the image comes into view
  img.referrerPolicy = 'no-referrer';
  img.setAttribute('loading', 'lazy');
  if (ctx.maxImageHeight) bound(img, ctx.maxImageHeight, ctx.isLink);
  /** What cannot be shown is a link to it, with why. */
  const fail = (e?: unknown) => {
    img.replaceWith(imageLink(src, alt, e instanceof Error ? e.message : '', ctx));
  };
  img.addEventListener('error', () => fail());
  if (typeof resolved === 'string') img.src = resolved;
  else if (resolved && 'read' in resolved) {
    img.dataset.pending = '';
    whenNear(img, (signal) => {
      const show = (url: string | undefined) => {
        if (signal.aborted) return;
        if (!url) return fail();
        img.src = url;
        delete img.dataset.pending;
      };
      resolved.read(signal).then(show, (e) => signal.aborted || fail(e));
    });
  } else if (resolved) {
    // a file being read (an archive's): shown once it is
    img.hidden = true;
    resolved.then((url) => {
      if (!url) return fail();
      img.src = url;
      img.hidden = false;
    }, fail);
  } else img.src = src;
  return img;
}

/** Calls `fn` once, as `el` comes within half a view of being seen; with no view around, or no way to know, now. */
function whenNear(el: Element, fn: (signal: AbortSignal) => void) {
  const stop = new AbortController();
  if (!getScope()) return fn(stop.signal);
  onCleanup(() => stop.abort());
  let isAsked = false;
  const ask = () => {
    if (isAsked) return;
    isAsked = true;
    fn(stop.signal);
  };
  // (`scrollMargin`: the same past the edge of what the text scrolls in, where a browser has it)
  const margins = { rootMargin: '50% 0px', scrollMargin: '50% 0px' };
  const seen = observeIntersection(
    el,
    (entries) => {
      if (!entries.some((e) => e.isIntersecting)) return;
      seen?.disconnect();
      ask();
    },
    margins,
  );
  if (!seen) ask();
}

/** An image at most `max` px high; a click or Enter shows it whole, and again bounded; a link's is the link's to press. */
function bound(img: HTMLImageElement, max: number, isLink = false) {
  img.style.setProperty('--md-image-max', `${max}px`);
  img.dataset.bounded = isLink ? 'link' : '';
  if (isLink) return;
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

/**
 * An image not loaded: its alt text (or its address), a link to it when it is on the web. Its words may name another
 * place than it leads to: the tooltip says the host, and why it is not shown. In a link: words of the link's.
 */
function imageLink(src: string, alt: string, why: string, ctx: InlineContext): Node {
  const text = alt || src;
  if (ctx.isLink) {
    if (!why) return document.createTextNode(text);
    const words = element('span', text);
    words.dataset.tip = why;
    return words;
  }
  if (!/^https?:/i.test(src)) {
    if (!why) return document.createTextNode(text);
    const el = document.createElement('span');
    el.className = classes.muted;
    explained(el, why);
    el.textContent = text;
    return el;
  }
  const a = document.createElement('a');
  a.href = src;
  a.target = '_blank';
  a.rel = 'noopener noreferrer';
  a.textContent = text;
  const host = URL.canParse(src) ? new URL(src).host : '';
  a.dataset.tip = !why || why.includes(host) ? why || host : `${host}: ${why}`;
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
