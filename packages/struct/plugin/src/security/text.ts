/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { locationName, queryInWords } from '@molstar/core/util/location-name';
import { stripControls } from '@molstar/core/util/line-of-words';

export { nameInWords, oneLine, quoted, stripControls } from '@molstar/core/util/line-of-words';

// Text from data is plain text, and locations in messages are redacted (`_spec/security.md`, Security › Text, Security ›
// Redaction). The views draw what these return as text nodes; nothing here builds markup.

/** A text from data as shown: controls and bidi overrides stripped, cut at `maxChars` code points with `…`. */
export interface PlainText {
  /** What a row or a label shows. */
  readonly text: string;
  /** The whole text, stripped, for the hover. */
  readonly full: string;
  /** Whether `text` was cut. */
  readonly cut: boolean;
}

/** `text` as plain text: stripped of controls and bidi overrides, cut at `maxChars` (`viewerSpec.text.labelMaxChars`). */
export function plainText(text: string, maxChars = 256): PlainText {
  const full = stripControls(text);
  // fast path: no code point can be past the bound
  if (full.length <= maxChars) return { text: full, full, cut: false };
  const points = Array.from(full);
  if (points.length <= maxChars) return { text: full, full, cut: false };
  return { text: `${points.slice(0, Math.max(0, maxChars - 1)).join('')}…`, full, cut: true };
}

/** A text that reads as a sentence, quoted (an uploader's note, a record's title: EC-229), stripped first. */
export function quoteText(text: string, maxChars = 256): PlainText {
  const p = plainText(text, maxChars);
  return { text: `“${p.text}”`, full: `“${p.full}”`, cut: p.cut };
}

const HasScheme = /^[a-z][a-z0-9+.-]*:/i;

/**
 * A location as a message, an issue or the log writes it: without credentials, query string and fragment
 * (`https://host/path?…`; of a query, what says which file it is: `queryInWords`); a `data:` location as its scheme alone, a file of a computer by its name (its folders say
 * whose it is). The whole location stays in the issue's detail.
 */
export function redactLocation(location: string): string {
  // cleaned as the URL parser reads a location (C0 controls and spaces at the ends, tabs and newlines anywhere), so
  // what is redacted is what would be read
  const s = location.replace(/^[\u0000-\u0020]+|[\u0000-\u0020]+$/g, '').replace(/[\t\n\r]/g, '');
  if (/^data:/i.test(s)) return 'data:…';
  if (/^blob:/i.test(s)) return 'blob:…';
  if (/^file:/i.test(s)) return locationName(s);
  const protocolRelative = /^[\\/]{2}/.test(s);
  if (!HasScheme.test(s) && !protocolRelative) {
    const cut = s.search(/[?#]/);
    return cut < 0 ? s : `${s.slice(0, cut)}?…`;
  }
  let url: URL;
  try {
    url = new URL(s, protocolRelative ? 'https://base.invalid/' : undefined);
  } catch {
    // not parsed: keep the scheme, drop what could hold a secret
    return protocolRelative ? '//…' : `${s.slice(0, s.indexOf(':') + 1)}…`;
  }
  // a scheme without hosts (`mailto:`, `javascript:`) keeps everything in its path: only the scheme is written
  if (!protocolRelative && url.host === '') return `${url.protocol}…`;
  const rest = url.search || url.hash || s.includes('?') || s.includes('#') ? '?…' : '';
  // credentials are left out by building the location from its parts
  // (an address inside it, a proxy's: its credentials and its query too, however often encoded; a parameter in a path)
  const path = url.pathname
    .replace(/(\/\/|%(?:25)*2F%(?:25)*2F)[^/]*?(?:@|%(?:25)*40)/gi, '$1')
    .replace(/(?:%(?:25)*3F|(?:[;&]|%(?:25)*(?:3B|26))[\w.-]+(?:=|%(?:25)*3D)).*$/i, '?…');
  // (what says which file it is, where the path does not: `get?id=1cbs`)
  const query = path.endsWith('?…') ? '' : queryInWords(path, url.search);
  const more = query ? `?${query}${url.hash && !query.endsWith('…') ? '&…' : ''}` : rest;
  return `${protocolRelative ? '' : url.protocol}//${url.host}${path}${path.endsWith('?…') ? '' : more}`;
}

/** Absolute locations inside a text (an engine's message, a server's error). */
const Locations = /\b[a-z][a-z0-9+.-]*:\/\/[^\s"'<>`]+|\bdata:[^\s"'<>`]+/gi;

/** `text` with every absolute location in it redacted (a message from the engine or a server names its URL). */
export function redactText(text: string): string {
  return text.replace(Locations, (m) => redactLocation(m));
}

/** A size bound in the person's words: `50 MB`, `1 GB`. */
export function bytesWord(n: number): string {
  const units = ['bytes', 'KB', 'MB', 'GB', 'TB'];
  let i = 0;
  let v = n;
  while (v >= 1024 && i < units.length - 1) {
    v /= 1024;
    i++;
  }
  return `${Number(v.toFixed(1))} ${units[i]}`;
}
