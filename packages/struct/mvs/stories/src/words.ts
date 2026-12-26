/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the page decides by a story's words: where its name is said, whether there is a text to lay out.

/** Whether a description starts with a heading of its own: then the step's title is not drawn over it. */
export const startsWithHeading = (markdown: string | undefined) => /^\s*#{1,6}[ \t]+\S/.test(markdown ?? '');

/** A text's words alone: no marks, no case, one space between them. */
const wordsOf = (text: string) =>
  text
    .replace(/[*_`#]/g, '')
    .replace(/\s+/g, ' ')
    .trim()
    .toLowerCase();

/** Whether the story's name is what the step's own heading (or its title, drawn as one) says: said once, large. */
export function repeatsName(name: string | undefined, step: { title: string; description: string } | undefined) {
  if (!name || !step) return false;
  const first = step.description.trimStart().split('\n', 1)[0];
  return wordsOf(startsWithHeading(step.description) ? first : step.title) === wordsOf(name);
}

/** What the page is laid out as: the text beside the scene, or the scene alone (no step has words, or the reader hid them). */
export function pageLayout(steps: readonly { readonly description: string }[], isHidden: boolean): 'both' | 'scene' {
  if (steps.length && !steps.some((s) => s.description.trim())) return 'scene';
  return isHidden ? 'scene' : 'both';
}

/**
 * A message as a sentence for a reader: no class before it, no option of the app's developer in it, an address as it is
 * written, a full stop after it.
 */
export function sentence(text: string): string {
  const t = text
    .trim()
    .replace(/^(?:\w*Error: )+/, '')
    .replace(/ ?\([^()]*\bconfig\.[^()]*\)/g, '')
    .replace(/\bthe scheme \S+ is not allowed/, 'only https: addresses are read');
  if (!t) return '';
  const first = /^[a-z][a-z0-9+.-]*:/.test(t) ? t[0] : t[0].toUpperCase();
  return `${first}${t.slice(1)}${/[.!?…]$/.test(t) ? '' : '.'}`;
}

/**
 * Why the story at `address` could not be read: `why` (a sentence), the whole address where it is not named, and what is
 * the likely reason where a browser says none.
 */
export function whyNotRead(why: string, address: string, page: string = globalThis.location?.href ?? ''): string {
  if (!address) return why;
  if (/Unexpected token .?<|<!doctype|<html/i.test(why)) return `${address} is a web page, not a story file.`;
  const status = /status code (\d{3})/.exec(why)?.[1];
  if (status)
    return status === '404'
      ? `There is no file at ${address}.`
      : `${address} could not be read: its server answered ${status}.`;
  // (what `@molstar/core` says where the browser does not tell)
  const isSilent = /Failed to download data|Failed to fetch/i.test(why);
  if (!isSilent) return why.includes(address) ? why : `${why} (${address})`;
  const from = originOf(page);
  if (page.startsWith('file:') && !/^https?:/i.test(address))
    return `${address} could not be read. A page opened from the disk cannot read files: serve its folder, or give the story itself.`;
  return from !== originOf(address)
    ? `${address} could not be read. Its server cannot be reached, or does not let other pages read it (CORS).`
    : `${address} could not be read. The server cannot be reached.`;
}

function originOf(address: string): string {
  try {
    return new URL(address).origin;
  } catch {
    return '';
  }
}
