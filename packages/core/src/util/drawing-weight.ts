/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What an SVG drawing comes to when it is drawn, read from its text: an element that is drawn again wherever another
// names it (`use`, a pattern, a marker, a mask, a filter) multiplies, so a kilobyte may ask for a billion, and a browser
// that draws it answers nothing else. Counted as a browser would unfold it, never less: where a rule or a value may
// reach an element it is taken to, and what cannot be read for sure is refused. The text may be anyone's: each pass over
// it is linear, each element's weight made once.

import { imageHeader } from './image-header.js';

export interface DrawingWeight {
  /** What is drawn: an element 1, one of a filter's `FilterStep`, a raster by its pixels, each as often as it is named. */
  readonly weight: number;
  /** The pixels of the rasters it holds, each once. */
  readonly pixels: number;
}

/**
 * The most a page shows unasked: whichever way it multiplies, a browser has it drawn in about a second, in a few where
 * each thing covers the whole picture (`@molstar/ui`'s `drawing-bound.browser.ts` measures it).
 */
export const MaxDrawingWeight = 200_000;

/** Why a drawing's weight is not known. */
export type DrawingProblem = 'malformed' | 'encoding' | 'entities' | 'circle' | 'depth' | 'animated-links' | 'raster';

/** A filter's step goes over all pixels of what it is on: as many elements. */
const FilterStep = 50;
/** A raster's pixels drawn in the time of an element. */
const PixelsAnElement = 10_000;
/** Elements in each other, those named counted: more than a drawing has, less than a stack holds. */
const MaxDepth = 400;
/** What entities may add to the text. */
const MaxEntityText = 1 << 20;

interface Element {
  readonly name: string;
  readonly id?: string;
  readonly classes?: readonly string[];
  readonly children: Element[];
  /** What it names, drawn once where it is (`isEach` false), or for each thing drawn in it (an inherited fill). */
  readonly links: Link[];
  /** Its own: 1, a filter's step's or a raster's. */
  readonly own: number;
  /** The corners of its line, a marker on each. */
  readonly corners: number;
  /** Memo: `undefined` not known yet, `null` being counted. */
  total?: Total | null;
}
interface Link {
  readonly to: string;
  readonly on: 'once' | 'each' | 'corner';
}
interface Total {
  readonly weight: number;
  readonly corners: number;
}

class Unknown extends Error {
  constructor(readonly problem: DrawingProblem) {
    super(problem);
  }
}

/** The weight of the drawing `text` is, or why it is not known. `holds`: how deep it is in drawings that hold it. */
export function drawingWeight(text: string, holds = 0): DrawingWeight | DrawingProblem {
  try {
    return weigh(text, holds);
  } catch (e) {
    if (e instanceof Unknown) return e.problem;
    throw e;
  }
}

function weigh(source: string, holds: number): DrawingWeight {
  const encoding = /^\ufeff?\s*<\?xml[^>]*?\sencoding\s*=\s*["']([^"']*)/.exec(source.slice(0, 1024))?.[1];
  // (read here as UTF-8: another reading of the same bytes would be another drawing)
  if (encoding && !/^(utf-?8|us-ascii|iso-8859-\d+|windows-\d+)$/i.test(encoding)) throw new Unknown('encoding');
  let pixels = 0;
  const raster = (uri: string): number => {
    const one = heldPicture(uri, holds);
    pixels += one.pixels;
    return one.weight;
  };
  const { all, css } = parse(source, raster);
  const byId = new Map<string, Element>();
  for (const e of all) if (e.id !== undefined && !byId.has(e.id)) byId.set(e.id, e);
  for (const e of all)
    if (Moves.has(e.name) && e.links.some((l) => byId.has(l.to))) throw new Unknown('animated-links');
  applyCss(css.join('\n'), all, raster);
  const root = all[0];
  if (!root || root.name !== 'svg') throw new Unknown('malformed');
  return { weight: totalOf(root, byId, 0).weight, pixels };
}

/** What is drawn where `e` is: its children, and what it names, whichever way it does. */
function totalOf(e: Element, byId: ReadonlyMap<string, Element>, depth: number): Total {
  if (e.total) return e.total;
  // (one that names itself: a browser leaves it out, after how much it has drawn is not known)
  if (e.total === null) throw new Unknown('circle');
  if (depth > MaxDepth) throw new Unknown('depth');
  e.total = null;
  let weight = e.own;
  let corners = e.corners;
  for (const c of e.children) {
    const t = totalOf(c, byId, depth + 1);
    weight += t.weight;
    corners += t.corners;
  }
  let each = 0;
  let onCorner = 0;
  for (const { to, on } of e.links) {
    const target = byId.get(to);
    if (!target) continue;
    const t = totalOf(target, byId, depth + 1);
    if (on === 'each') each += t.weight;
    else if (on === 'corner') onCorner += t.weight;
    else {
      weight += t.weight;
      corners += t.corners;
    }
  }
  weight = weight * (1 + each) + corners * onCorner;
  return (e.total = { weight, corners });
}

/** An SMIL element: what it sets may be a name of another. */
const Moves = new Set(['set', 'animate', 'animateTransform', 'animateMotion', 'animateColor']);
/** Of a property not here, what it names is drawn once where it is set; these pass on to what is in the element. */
const Inherited = /^(fill|stroke|marker(-start|-mid|-end)?|--.*)$/i;

/** What a value of the property `name` names (`links`); returns the weight of its rasters. */
function linkOf(name: string, url: string, links: Link[], raster: (uri: string) => number): number {
  if (isPicture(url)) return raster(url);
  if (url.includes('#')) links.push({ to: fragment(url), on: onOf(name) });
  return 0;
}
const onOf = (name: string): Link['on'] => (!Inherited.test(name) ? 'once' : /^marker/i.test(name) ? 'corner' : 'each');

const isPicture = (url: string) => /^\s*data:/i.test(url) && !/^\s*data:(font|application\/(x-)?font)/i.test(url);

function fragment(url: string): string {
  const f = url.slice(url.lastIndexOf('#') + 1).trim();
  try {
    return decodeURIComponent(f);
  } catch {
    return f;
  }
}

/** A picture in the text itself: a raster by its header, a drawing by its own weight; anything else is not known. */
function heldPicture(uri: string, holds: number): DrawingWeight {
  const bytes = dataBytes(uri);
  const header = bytes && imageHeader(bytes);
  if (header) {
    const pixels = header.width * header.height;
    return { weight: 1 + pixels / PixelsAnElement, pixels };
  }
  if (!bytes || holds >= 2) throw new Unknown('raster');
  const inner = drawingWeight(new TextDecoder().decode(bytes), holds + 1);
  if (typeof inner === 'string') throw new Unknown(inner === 'malformed' ? 'raster' : inner);
  return inner;
}

function dataBytes(uri: string): Uint8Array | undefined {
  const at = uri.indexOf(',');
  if (at < 0) return undefined;
  const isBase64 = /;\s*base64\s*$/i.test(uri.slice(0, at));
  try {
    const body = decodeURIComponent(uri.slice(at + 1).replace(/%(?![0-9a-f]{2})/gi, '%25'));
    if (!isBase64) return new TextEncoder().encode(body);
    return Uint8Array.from(atob(body.replace(/\s+/g, '')), (c) => c.charCodeAt(0));
  } catch {
    // (an escape that is no UTF-8: bytes as they are, which no drawing has and a raster's header may)
    try {
      const body = uri.slice(at + 1).replace(/%([0-9a-f]{2})/gi, (_, h) => String.fromCharCode(parseInt(h, 16)));
      return Uint8Array.from(isBase64 ? atob(body.replace(/\s+/g, '')) : body, (c) => c.charCodeAt(0) & 255);
    } catch {
      return undefined;
    }
  }
}

// --- The text --------------------------------------------------------------------------------------------

const NameEnd = /[\s/>=]/g;
const NotSpace = /\S/g;

function parse(text: string, raster: (uri: string) => number): { all: Element[]; css: string[] } {
  const all: Element[] = [];
  const css: string[] = [];
  const open: { readonly e: Element; readonly tag: string; text: string }[] = [];
  let entities: ReadonlyMap<string, string> = new Map();
  let added = 0;
  const plain = (s: string): string => {
    if (!s.includes('&')) return s;
    return s.replace(/&(#x[0-9a-f]+|#\d+|[^;&\s]+);/gi, (_, n: string) => {
      if (n[0] === '#') {
        const code = /^#x/i.test(n) ? parseInt(n.slice(2), 16) : parseInt(n.slice(1), 10);
        return code > 0 && code <= 0x10ffff ? String.fromCodePoint(code) : '';
      }
      const v = Named[n as keyof typeof Named] ?? entities.get(n) ?? '';
      if ((added += v.length) > MaxEntityText) throw new Unknown('entities');
      return v;
    });
  };
  const next = (find: string, from: number) => {
    const i = text.indexOf(find, from);
    if (i < 0) throw new Unknown('malformed');
    return i;
  };
  const search = (re: RegExp, from: number) => {
    re.lastIndex = from;
    const m = re.exec(text);
    if (!m) throw new Unknown('malformed');
    return m.index;
  };
  for (let at = 0; ; ) {
    const lt = text.indexOf('<', at);
    const top = open[open.length - 1];
    if (top?.e.name === 'style' && lt > at) top.text += plain(text.slice(at, lt));
    if (lt < 0) break;
    if (text.startsWith('<!--', lt)) at = next('-->', lt + 4) + 3;
    else if (text.startsWith('<![CDATA[', lt)) {
      at = next(']]>', lt + 9) + 3;
      if (top?.e.name === 'style') top.text += text.slice(lt + 9, at - 3);
    } else if (text.startsWith('<?', lt)) {
      if (text.startsWith('xml-stylesheet', lt + 2)) throw new Unknown('malformed');
      at = next('?>', lt + 2) + 2;
    } else if (text.startsWith('<!', lt)) {
      const close = next('>', lt);
      const inner = text.indexOf('[', lt);
      if (inner < 0 || inner > close) at = close + 1;
      else {
        const end = endOfSubset(text, inner + 1);
        entities = entitiesOf(text.slice(inner + 1, end));
        at = next('>', end) + 1;
      }
    } else if (text[lt + 1] === '/') {
      at = next('>', lt) + 1;
      const tag = text.slice(lt + 2, at - 1).trim();
      const last = open.pop();
      if (last?.tag !== tag) throw new Unknown('malformed');
      if (last.e.name === 'style') css.push(last.text);
    } else {
      let i = search(NameEnd, lt + 1);
      const tag = text.slice(lt + 1, i);
      const attributes: [string, string][] = [];
      let isEmpty = false;
      for (;;) {
        i = search(NotSpace, i);
        if (text[i] === '>') break;
        if (text[i] === '/') {
          if (text[i + 1] !== '>') throw new Unknown('malformed');
          isEmpty = true;
          i++;
          break;
        }
        const to = search(NameEnd, i);
        const name = text.slice(i, to);
        const eq = search(NotSpace, to);
        if (text[eq] !== '=' || !name) throw new Unknown('malformed');
        const from = search(NotSpace, eq + 1);
        const quote = text[from];
        if (quote !== '"' && quote !== "'") throw new Unknown('malformed');
        const end = next(quote, from + 1);
        attributes.push([name, plain(text.slice(from + 1, end))]);
        i = end + 1;
      }
      at = i + 1;
      const e = elementOf(localName(tag), attributes, raster);
      all.push(e);
      top?.e.children.push(e);
      if (!isEmpty) open.push({ e, tag, text: '' });
    }
  }
  if (open.length) throw new Unknown('malformed');
  return { all, css };
}

const Named = { lt: '<', gt: '>', amp: '&', quot: '"', apos: "'" } as const;
const localName = (name: string) => name.slice(name.indexOf(':') + 1);

/** The end of a document type's own part: its `]`, past the quoted and the comments. */
function endOfSubset(text: string, from: number): number {
  const re = /<!--[\s\S]*?-->|"[^"]*"|'[^']*'|\]/g;
  re.lastIndex = from;
  for (let m = re.exec(text); m; m = re.exec(text)) if (m[0] === ']') return m.index;
  throw new Unknown('malformed');
}

/** The plain entities (a drawing program's namespaces); one that holds markup or another is refused. */
function entitiesOf(subset: string): Map<string, string> {
  const out = new Map<string, string>();
  const text = subset.replace(/<!--[\s\S]*?-->/g, ' ');
  for (const m of text.matchAll(/<!ENTITY\s+(?:([^\s"'%]+)\s+(?:"([^"]*)"|'([^']*)')\s*>)?/g)) {
    const value = m[2] ?? m[3];
    if (value === undefined || /[<&%]/.test(value)) throw new Unknown('entities');
    if (!out.has(m[1])) out.set(m[1], value);
  }
  // (an attribute given by the document type is on elements that do not say it)
  if (/<!ATTLIST|%[^\s;]+;/.test(text)) throw new Unknown('entities');
  return out;
}

function elementOf(
  name: string,
  attributes: readonly (readonly [string, string])[],
  raster: (uri: string) => number,
): Element {
  let id: string | undefined;
  let classes: string[] | undefined;
  let own = /^fe[A-Z]/.test(name) ? FilterStep : 1;
  let corners = 0;
  const links: Link[] = [];
  for (const [full, value] of attributes) {
    const attribute = localName(full);
    if (attribute === 'id') id ??= value.trim();
    else if (attribute === 'class') classes = value.split(/\s+/).filter(Boolean);
    else if (attribute === 'href' || attribute === 'src') {
      if (isPicture(value)) own += raster(value);
      // (a link to go to draws nothing)
      else if (name !== 'a' && value.includes('#')) links.push({ to: fragment(value), on: 'once' });
    } else if (attribute === 'style') {
      readCss(value, (_, property, url) => (own += linkOf(property, url, links, raster)));
    } else {
      if ((attribute === 'd' || attribute === 'points') && name !== 'glyph') corners += value.length >> 1;
      if (Moves.has(name) && /^(to|from|by|values)$/.test(attribute))
        for (const m of value.matchAll(/#([^\s;)"']+)/g)) links.push({ to: fragment(m[0]), on: 'once' });
      if (/[(\\]/.test(value))
        readCss(`${attribute}:${value}`, (_, property, url) => (own += linkOf(property, url, links, raster)));
    }
  }
  if (/^(line|polyline|polygon|path)$/.test(name)) corners += 2;
  return { name, ...(id ? { id } : {}), ...(classes ? { classes } : {}), children: [], links, own, corners };
}

// --- Its style sheets ------------------------------------------------------------------------------------

// A comment, a string, an address without quotes, an escape, what sets a rule or a declaration apart; the rest.
const CssToken =
  /\/\*[\s\S]*?(?:\*\/|$)|"((?:\\[\s\S]|[^"\\\n\r\f])*)"?|'((?:\\[\s\S]|[^'\\\n\r\f])*)'?|url\((?!\s*["'])((?:\\[\s\S]|[^)\\])*)\)?|\\(?:[0-9a-f]{1,6}\s?|[\s\S]|$)|[{};]|[^"'\\{};/u]+|[/u]/gi;

const unescaped = (s: string) =>
  s.replace(/\\(?:([0-9a-f]{1,6})\s?|([\s\S])|$)/gi, (_, hex?: string, c?: string) => {
    const code = hex ? Number.parseInt(hex, 16) : 0;
    return hex ? (code > 0 && code <= 0x10ffff ? String.fromCodePoint(code) : '\ufffd') : (c ?? '');
  });

/** Each address in the declarations of `css`, with its property and the selector it is under (none: a `style`). */
function readCss(css: string, onUrl: (selector: string | undefined, property: string, url: string) => void) {
  const selectors: string[] = [];
  let part = '';
  const tell = (url: string) => {
    const at = part.indexOf(':');
    onUrl(selectors[selectors.length - 1], (at < 0 ? '' : part.slice(0, at)).trim(), url.trim());
  };
  for (const [token, double, single, url] of css.matchAll(CssToken)) {
    const text = double ?? single;
    if (text !== undefined) {
      const value = unescaped(text);
      if (/url\(\s*$/i.test(part.slice(-256)) || isPicture(value)) tell(value);
      part += '""';
    } else if (url !== undefined) {
      tell(unescaped(url));
      part += 'url()';
    } else if (token === '{') {
      selectors.push(part);
      part = '';
    } else if (token === ';') part = '';
    else if (token === '}') {
      selectors.pop();
      part = '';
    } else if (token[0] === '\\') {
      const c = unescaped(token);
      // (`url` spelled so is another token than the one read here)
      if (/[url(]/i.test(c)) throw new Unknown('malformed');
      part += /[\w#-]/.test(c) ? c : '\ufffd';
    } else if (!token.startsWith('/*')) part += token;
  }
}

/** What the sheets' rules name, on each element a rule may reach: by the last part of its selector, or any. */
function applyCss(css: string, all: readonly Element[], raster: (uri: string) => number) {
  const rules = new Map<string, { readonly links: Link[]; own: number }>();
  readCss(css, (selector = '', property, url) => {
    let rule = rules.get(selector);
    if (!rule) rules.set(selector, (rule = { links: [], own: 0 }));
    rule.own += linkOf(property, url, rule.links, raster);
  });
  // (each is asked of each element)
  if (rules.size > 1000) throw new Unknown('malformed');
  for (const [selector, { links, own }] of rules) {
    const reach = reachOf(selector);
    for (const e of all) {
      if (!reach(e)) continue;
      e.links.push(...links);
      (e as { own: number }).own += own;
    }
  }
}

function reachOf(selector: string): (e: Element) => boolean {
  // what is not read (a function, an attribute, nesting, a keyframe) may be any element
  if (/[([&@%\ufffd]|^\s*(from|to)\s*(,|$)|^\s*$/i.test(selector)) return () => true;
  const parts = selector.split(',').map((s) => {
    const last = /[^\s>+~]*$/.exec(s.trim())![0].replace(/::?[\w-]+/g, '');
    return {
      tag: /^[^.#*|]+/.exec(last.slice(last.indexOf('|') + 1))?.[0],
      id: /#([^.#]+)/.exec(last)?.[1],
      classes: [...last.matchAll(/\.([^.#]+)/g)].map((x) => x[1]),
    };
  });
  return (e) =>
    parts.some(
      ({ tag, id, classes }) =>
        (!tag || tag.toLowerCase() === e.name.toLowerCase()) &&
        (!id || id === e.id) &&
        classes.every((c) => e.classes?.includes(c)),
    );
}
