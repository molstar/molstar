/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Text from data is plain text, and locations in messages are redacted (`_spec/security.md`, Security › Text, Security ›
// Redaction). The views draw what these return as text nodes; nothing here builds markup.

/**
 * C0 controls but tab and newline, DEL and the C1 controls, the bidi embeddings and overrides (U+202A–U+202E) and the
 * isolates (U+2066–U+2069): what lets a label reorder or hide what is shown around it.
 */
const Controls = /[\u0000-\u0008\u000b-\u001f\u007f-\u009f‪-‮⁦-⁩]/g;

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

/** `text` without its control characters and bidi overrides (tab and newline kept). */
export function stripControls(text: string): string {
  Controls.lastIndex = 0;
  return Controls.test(text) ? text.replace(Controls, '') : text;
}

/** A text that reads as a sentence, quoted (an uploader's note, a record's title: EC-229), stripped first. */
export function quoteText(text: string, maxChars = 256): PlainText {
  const p = plainText(text, maxChars);
  return { text: `“${p.text}”`, full: `“${p.full}”`, cut: p.cut };
}

const HasScheme = /^[a-z][a-z0-9+.-]*:/i;

/**
 * A location as a message, an issue or the log writes it: without credentials, query string and fragment
 * (`https://host/path?…`); a `data:` location as its scheme alone. The whole location stays in the issue's detail.
 */
export function redactLocation(location: string): string {
  // cleaned as the URL parser reads a location (C0 controls and spaces at the ends, tabs and newlines anywhere), so
  // what is redacted is what would be read
  const s = location.replace(/^[\u0000-\u0020]+|[\u0000-\u0020]+$/g, '').replace(/[\t\n\r]/g, '');
  if (/^data:/i.test(s)) return 'data:…';
  if (/^blob:/i.test(s)) return 'blob:…';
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
  if (!protocolRelative && url.host === '' && url.protocol !== 'file:') return `${url.protocol}…`;
  const rest = url.search || url.hash || s.includes('?') || s.includes('#') ? '?…' : '';
  // credentials are left out by building the location from its parts
  return `${protocolRelative ? '' : url.protocol}//${url.host}${url.pathname}${rest}`;
}

/** Absolute locations inside a text (an engine's message, a server's error). */
const Locations = /\b[a-z][a-z0-9+.-]*:\/\/[^\s"'<>`]+|\bdata:[^\s"'<>`]+/gi;

/** `text` with every absolute location in it redacted (a message from the engine or a server names its URL). */
export function redactText(text: string): string {
  return text.replace(Locations, (m) => redactLocation(m));
}
