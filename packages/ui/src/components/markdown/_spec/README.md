# Markdown and inline HTML: the specification

`components/markdown`: `Markdown` (`markdown.ts`), a description's several lines; `inlineHtml` and `InlineHtml`
(`inline-html.ts`), a label line in `html`. The rules the code relies on and why.

## 1. Markdown

A small, safe renderer for descriptions: no HTML is parsed, everything becomes DOM nodes; links go to the host or
`onLink`; images load from `data:` and the page's origin only unless the host resolves them or opts in (`remoteImages`).
Its doc comment lists what it reads.

## 2. Inline HTML

- **What a label line in `html` is** (the engine's labels, a provider's line): inline markup on one line or a few,
  `inlineHtml(source)` → a `DocumentFragment`; `InlineHtml({ source, class? })` a `span` holding it.
- **An allowlist** (`InlineHtmlTags`): `b`, `strong`, `i`, `em`, `sub`, `sup`, `small`, `br`, case-insensitive. Each
  becomes its element with **no attributes** (`onclick`, `style`, `href`: dropped). Any other tag (`<script>`, `<img>`,
  `<a>`) is **text**, shown as written. Why: a label is read, never run or loaded from; the few tags a label needs carry
  no behavior.
- **Never `innerHTML`**: nodes are made one by one (`createElement`, `createTextNode`). Why: the parser is the only
  door; a browser's HTML parser would bring the whole language.
- **Structure**: tags nest; what is left open closes at the end; a close ends the closest open of its name, and what
  opened inside it; a close with no open of its name is text.
- **Text**: character references are the characters they name (`decodeHtmlEntities`), after the tags are read, so
  `&lt;b&gt;` is text, never a tag; bidi controls and other characters stay as they are (a provider escapes the data it
  puts into its markup: security, text from data is text).
