/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A person's words in a page, as words.

const Escapes: Readonly<Record<string, string>> = { '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' };
export const escaped = (text: string) => text.replace(/[&<>"]/g, (c) => Escapes[c]);

/** What a page is made from: what is said, the words of the link, its address. */
export type Source = readonly [said: string, words: string, address: string];

export const sourceSpans = (sources: readonly Source[]) =>
  sources
    .map(
      ([said, words, address]) =>
        `\n      <span>${escaped(said)}: <a href="${escaped(address)}">${escaped(words)}</a></span>`,
    )
    .join('');
