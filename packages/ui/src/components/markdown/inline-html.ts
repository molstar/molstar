/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The safe inline-HTML parser (markdown _spec §2): a label line in `html` (the engine's labels) as DOM nodes, an
// allowlist of inline tags, never `innerHTML`. Beside `Markdown`, which parses no HTML at all.

import { decodeHtmlEntities } from '@molstar/core/util/html-entities';

/** The tags made into elements: bold, italic, sub- and superscript, small, a line break. */
export const InlineHtmlTags: ReadonlySet<string> = new Set(['b', 'strong', 'i', 'em', 'sub', 'sup', 'small', 'br']);

/** How deep allowlisted tags nest; past it, a tag is text (a label is a line, not a tree). */
export const InlineHtmlMaxDepth = 16;

/** A tag as written: `<b>`, `</b>`, `<br/>`, `<a href="…">`. */
const Tag = /<(\/?)([a-zA-Z][a-zA-Z0-9-]*)(?:\s[^<>]*|\/)?>/g;

/**
 * `source` as nodes: an allowlisted tag becomes its element with no attributes (`onclick`, `style`, `href` dropped); any
 * other tag stays as its text (`<script>` is shown, never run); character references are the characters they name
 * (`&amp;` `&lt;b&gt;` is text, not a tag); a close with no open of its name is text; what is left open closes at the
 * end; the closest open of a name closes with what opened inside it; past `InlineHtmlMaxDepth` open tags, a tag is text. Text is text: bidi controls and the like stay as
 * they are. Why: a label provider writes markup (`<b>Item 23</b>`) and escapes the data it puts in it; the reader never
 * runs or loads anything from a label.
 */
export function inlineHtml(source: string, doc: Document = document): DocumentFragment {
  const root = doc.createDocumentFragment();
  const open: { name: string; el: Element }[] = [];
  // How many of each name are open: a close with none is text at once, so a close never scans the stack in vain.
  const counts = new Map<string, number>();
  const parent = (): Node => open.at(-1)?.el ?? root;
  const text = (s: string) => {
    if (s) parent().appendChild(doc.createTextNode(decodeHtmlEntities(s)));
  };
  let at = 0;
  for (const m of source.matchAll(Tag)) {
    const name = m[2].toLowerCase();
    const closing = m[1] === '/';
    text(source.slice(at, m.index));
    at = m.index + m[0].length;
    if (!InlineHtmlTags.has(name)) {
      // Shown as written: its characters, not decoded (what was typed is what is read).
      parent().appendChild(doc.createTextNode(m[0]));
      continue;
    }
    if (name === 'br') {
      if (!closing) parent().appendChild(doc.createElement('br'));
      continue;
    }
    if (!closing) {
      if (open.length >= InlineHtmlMaxDepth) {
        parent().appendChild(doc.createTextNode(m[0]));
        continue;
      }
      const el = doc.createElement(name);
      parent().appendChild(el);
      open.push({ name, el });
      counts.set(name, (counts.get(name) ?? 0) + 1);
      continue;
    }
    if (!counts.get(name)) {
      parent().appendChild(doc.createTextNode(m[0]));
      continue;
    }
    // Pops to the closest open of its name (each tag is popped once: linear over the line).
    for (;;) {
      const top = open.pop()!;
      counts.set(top.name, counts.get(top.name)! - 1);
      if (top.name === name) break;
    }
  }
  text(source.slice(at));
  return root;
}

/** A label line in `html` as a `span` (its nodes inside), for a view to place. */
export function InlineHtml(props: { source: string; class?: string }): HTMLElement {
  const span = document.createElement('span');
  if (props.class) span.className = props.class;
  span.append(inlineHtml(props.source));
  return span;
}
