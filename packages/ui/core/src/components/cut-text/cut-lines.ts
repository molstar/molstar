/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type MaybeReactive, watch } from '../../dom/index.js';
import { held } from '../../state.js';
import { wordsIn } from '../../styles/cut.js';
import { classes } from './_generated/cut-text.module.css.js';

/** A longer word (an address, a path) may be cut inside: kept whole it would leave most of a line empty. */
const LongWord = 24;

/**
 * Text that wraps onto a few lines at most (`-webkit-line-clamp`: a status message), written so its last line ends
 * after a whole word, then "…" (styles §10): the browser cuts inside plain text, and never inside a box, so each word is
 * one. Nothing is measured; a reader and a copy have the text as it is.
 */
export function wholeWords(text: MaybeReactive<string>): HTMLElement {
  const el = document.createElement('span');
  const write = (text: string) => {
    const parts: (string | Node)[] = [];
    for (const run of text.split(/(\s+)/u)) {
      if (!run) continue;
      if (!run.trim()) parts.push(run);
      else
        for (const word of wordsIn(run)) {
          if (word.length > LongWord) parts.push(word);
          else {
            const box = document.createElement('span');
            box.className = classes.word;
            box.textContent = word;
            parts.push(box);
          }
        }
    }
    el.replaceChildren(...parts);
  };
  // plain words, as a message's: written once, nothing followed
  if (typeof text === 'string') write(text);
  else {
    const now = held<string>(text, '');
    watch([now], () => write(now.value));
  }
  return el;
}
