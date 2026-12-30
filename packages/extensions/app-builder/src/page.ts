/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A page's HTML as text: the tags that name files, and the page with its files in it. The text around them stays as it is
// written, so no parser that writes it again.

import { toBase64 } from '@molstar/core/util/base64';
import { mediaType } from './media-types.js';
import { packedScript, UnpackScript } from './unpack.js';

/** A tag of the page (not in a comment, nor in a script's or a style's text). */
export interface Tag {
  /** Lower case. */
  readonly name: string;
  readonly attributes: Readonly<Record<string, string>>;
  /** Of the tag, with what a script or a style has in it and its end. */
  readonly start: number;
  readonly end: number;
  /** What a script or a style has in it. */
  readonly text: string;
}

const Entities: Readonly<Record<string, string>> = { amp: '&', lt: '<', gt: '>', quot: '"', '#39': "'", apos: "'" };
const plain = (value: string) => value.replace(/&(amp|lt|gt|quot|#39|apos);/g, (_, name: string) => Entities[name]);
export const escapeAttribute = (value: string) => value.replaceAll('&', '&amp;').replaceAll('"', '&quot;');

export function tagsOf(html: string): Tag[] {
  const tags: Tag[] = [];
  const next = /<!--[\s\S]*?(?:-->|$)|<([a-z][\w-]*)((?:[^>"']|"[^"]*"|'[^']*')*)>/gi;
  for (let m = next.exec(html); m; m = next.exec(html)) {
    if (!m[1]) continue;
    const name = m[1].toLowerCase();
    const attributes: Record<string, string> = {};
    for (const a of m[2].matchAll(/([^\s"'=/>]+)(?:\s*=\s*(?:"([^"]*)"|'([^']*)'|([^\s"'>]+)))?/g))
      attributes[a[1].toLowerCase()] ??= plain(a[2] ?? a[3] ?? a[4] ?? '');
    let text = '';
    let end = next.lastIndex;
    if (/^(?:script|style|textarea|title|template)$/.test(name)) {
      const close = new RegExp(`</${name}\\s*>`, 'gi');
      close.lastIndex = end;
      const c = close.exec(html);
      text = html.slice(end, c?.index ?? html.length);
      // (what is in a template is of the page)
      if (name !== 'template') end = next.lastIndex = c ? close.lastIndex : html.length;
    }
    tags.push({ name, attributes, start: m.index, end, text });
  }
  return tags;
}

/** Text of a script that can stand in a page: nothing in it ends the script, or begins a comment. */
export const inlineScript = (code: string) => code.replace(/<(?=\/script|!--)/gi, '\\x3c');

export const dataUrl = (bytes: Uint8Array, type: string) => `data:${type};base64,${toBase64(bytes)}`;

export interface InlinedPage {
  readonly html: string;
  /** What the page names that is not in it: an outside address, a file that is not there, a module. */
  readonly left: readonly { readonly address: string; readonly why: 'outside' | 'missing' | 'module' }[];
}

const isOutside = (address: string) => /^(?:[a-z][a-z0-9+.-]*:|\/\/)/i.test(address);
/** The attributes that name a file, by tag. */
export const FileAttributes: Readonly<Record<string, readonly string[]>> = {
  img: ['src', 'srcset'],
  audio: ['src'],
  video: ['src', 'poster'],
  source: ['src', 'srcset'],
  track: ['src'],
  embed: ['src'],
  object: ['data'],
  input: ['src'],
  image: ['href', 'xlink:href'],
};

/** An address's path as a file's name; a `%` that encodes nothing is itself. */
export function filePath(address: string): string {
  const path = address.replace(/[?#].*$/, '').replace(/^(?:\.?\/)+/, '');
  try {
    return decodeURIComponent(path);
  } catch {
    return path;
  }
}

/** The files a `srcset` names, each put as `by` says; undefined keeps it. */
export async function eachOfSet(value: string, by: (address: string) => Promise<string | undefined>): Promise<string> {
  const parts: string[] = [];
  for (const m of value.matchAll(/\s*(\S*[^\s,])(\s+[^\s,]+)?\s*(?:,|$)/g))
    parts.push(`${(await by(m[1])) ?? m[1]}${m[2] ?? ''}`);
  return parts.join(', ');
}

/** A tag's text with another value of an attribute. */
export const withValue = (tag: string, attribute: string, value: string): string =>
  tag.replace(
    new RegExp(`(\\s${attribute}\\s*=\\s*)(?:"[^"]*"|'[^']*'|[^\\s"'>]+)`, 'i'),
    (_, before: string) => `${before}"${escapeAttribute(value)}"`,
  );

/**
 * The page with its scripts, styles and pictures in it, a long script compressed (`unpack.ts`). `read` gives a file by its path from the page, undefined where
 * there is none.
 */
export async function inlinePage(
  html: string,
  read: (path: string) => Promise<Uint8Array | undefined>,
): Promise<InlinedPage> {
  const left: InlinedPage['left'][number][] = [];
  const decode = (bytes: Uint8Array) => new TextDecoder().decode(bytes);
  /** The file at `address`, none that is outside or missing (told). */
  const take = async (address: string): Promise<Uint8Array | undefined> => {
    if (/^(?:data:|blob:|#)/i.test(address) || address === '') return undefined;
    if (isOutside(address)) return void left.push({ address, why: 'outside' });
    const found = await read(filePath(address));
    if (!found) left.push({ address, why: 'missing' });
    return found;
  };
  /** A style sheet at `at` with its files in it. */
  const style = async (css: string, at: string): Promise<string> => {
    const parts: string[] = [];
    let from = 0;
    for (const m of css.matchAll(/url\(\s*(?:"([^"]*)"|'([^']*)'|([^)"'\s]+))\s*\)/g)) {
      const address = m[1] ?? m[2] ?? m[3];
      if (/^(?:data:|#)/i.test(address)) continue;
      const path = isOutside(address) ? address : new URL(address, `https://page.invalid/${at}`).pathname.slice(1);
      const bytes = await take(path);
      if (!bytes) continue;
      parts.push(css.slice(from, m.index), `url("${dataUrl(bytes, mediaType(path))}")`);
      from = m.index + m[0].length;
    }
    return (parts.join('') + css.slice(from)).replace(/<(?=\/style)/gi, '\\3c ');
  };

  const out: string[] = [];
  /** Scripts that ran once the page was read (`defer`), which one in the page cannot: at its end. */
  const later: string[] = [];
  let from = 0;
  let hasUnpack = false;
  const put = (tag: Tag, text: string) => {
    out.push(html.slice(from, tag.start), text);
    from = tag.end;
  };
  for (const tag of tagsOf(html)) {
    if (tag.start < from) continue;
    const { name, attributes: a } = tag;
    if (name === 'script' && a.src !== undefined) {
      if (a.type === 'module') {
        left.push({ address: a.src, why: 'module' });
        continue;
      }
      const bytes = await take(a.src);
      if (!bytes) continue;
      const code = decode(bytes);
      const packed = await packedScript(code);
      const unpack = packed && !hasUnpack ? `<script>${UnpackScript}</script>\n` : '';
      hasUnpack ||= !!packed;
      const script = packed
        ? `${unpack}<script data-file="${escapeAttribute(a.src)}">${packed}</script>`
        : `<script>${inlineScript(code)}</script>`;
      put(tag, 'defer' in a ? '' : script);
      if ('defer' in a) later.push(script);
    } else if (name === 'link' && /\bstylesheet\b/i.test(a.rel ?? '') && a.href) {
      const bytes = await take(a.href);
      const media = a.media ? ` media="${escapeAttribute(a.media)}"` : '';
      if (bytes) put(tag, `<style${media}>${await style(decode(bytes), a.href.replace(/^\.\//, ''))}</style>`);
    } else if (name === 'style') {
      const css = await style(tag.text, '');
      if (css !== tag.text)
        put(
          tag,
          html.slice(tag.start, tag.end).replace(tag.text, () => css),
        );
    } else {
      const own = html.slice(tag.start, tag.end);
      let now = own;
      const inPage = async (address: string) => {
        const bytes = await take(address);
        return bytes && dataUrl(bytes, mediaType(address));
      };
      for (const attribute of name === 'link' && /\bicon\b/i.test(a.rel ?? '')
        ? ['href']
        : (FileAttributes[name] ?? [])) {
        const said = a[attribute];
        if (!said) continue;
        const value = attribute === 'srcset' ? await eachOfSet(said, inPage) : await inPage(said);
        if (value !== undefined && value !== said) now = withValue(now, attribute, value);
      }
      if (now !== own) put(tag, now);
    }
  }
  out.push(html.slice(from));
  let page = out.join('');
  if (later.length) {
    // the last end of the body that is the page's own, not one in a script's text
    const spans = tagsOf(page).filter((t) => /^(?:script|style)$/.test(t.name));
    const ends = [...page.matchAll(/<\/body\s*>/gi)].filter(
      (m) => !spans.some((s) => m.index > s.start && m.index < s.end),
    );
    const at = ends.at(-1)?.index ?? page.length;
    page = `${page.slice(0, at)}${later.join('\n')}\n${page.slice(at)}`;
  }
  return { html: page, left };
}
