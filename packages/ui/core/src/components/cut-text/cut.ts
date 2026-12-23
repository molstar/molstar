/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { setAttr, setText } from '../../dom/writes.js';
import { cutWords } from '../../styles/cut.js';
import { classes } from './_generated/cut-text.module.css.js';

/** No line shows more: past it the words drawn are not made (a file's whole content given as a name). */
const MostDrawn = 2000;

/**
 * Writes `text` into `el` as cut text (styles §10): whole where it fits, else cut after a whole word with "…", by the
 * styles alone (nothing measured or listened to). For elements made without JSX (`CutText` else); written again, only
 * what changed is touched. `trails`: it follows a name in a `CutLine` (or an element of `cutLineClass`) and is dropped
 * whole where not even a word of it fits. The element's text stays the whole one: a reader's, a copy's, the tip's.
 */
export function writeCutText(el: HTMLElement, text: string, trails = false): void {
  // the same again (a row pointed at another of the same words): nothing to write
  if (text && el.textContent === text && el.hasAttribute('data-words') && el.hasAttribute('data-trails') === trails)
    return;
  el.classList.add(classes.cut);
  if (!text) el.replaceChildren();
  else {
    let whole = el.firstElementChild?.firstChild as Text | null | undefined;
    if (!whole) {
      const span = document.createElement('span');
      span.className = classes.whole;
      whole = document.createTextNode('');
      span.append(whole);
      el.replaceChildren(span);
    }
    setText(whole, text);
  }
  setAttr(el, 'data-words', text ? cutWords(text.length > MostDrawn ? text.slice(0, MostDrawn) : text, trails) : false);
  setAttr(el, 'data-trails', trails);
}

/** The class of a line of a name and what trails it (`CutLine`), for elements made without JSX. */
export const cutLineClass: string = classes.line;
