# Markdown and inline HTML: the specification

`components/markdown`: `Markdown` (`markdown.ts`), a description's several lines; `inlineHtml` and `InlineHtml`
(`inline-html.ts`), a label line in `html`. The rules the code relies on and why.

## 1. Markdown

A small, safe renderer for descriptions: no HTML is parsed, everything becomes DOM nodes; links go to the host or
`onLink`; images load from `data:` and the page's origin only unless the host resolves them or opts in (`remoteImages`).
Its doc comment lists what it reads.

- **Button links**: `[[label]](href)` (MolViewSpec's form) is the link of `[label](href)` with a button's surface
  (`.button`); the host and `onLink` get the same `href`. Why: the stories' descriptions write their command buttons
  this way, and a link that reads as literal text runs nothing.
- **Destinations** hold balanced parentheses, four deep (CommonMark's rule, bounded): a story's MolScript query link is
  encoded with `encodeURIComponent`, which leaves `(` and `)`.

## 2. Inline HTML

- **What a label line in `html` is** (the engine's labels, a provider's line): inline markup on one line or a few,
  `inlineHtml(source)` → a `DocumentFragment`; `InlineHtml({ source, class? })` a `span` holding it.
- **An allowlist** (`InlineHtmlTags`): `b`, `strong`, `i`, `em`, `sub`, `sup`, `small`, `br`, case-insensitive. Each
  becomes its element with **no attributes** (`onclick`, `style`, `href`: dropped). Any other tag (`<script>`, `<img>`,
  `<a>`) is **text**, shown as written. Why: a label is read, never run or loaded from; the few tags a label needs carry
  no behavior.
- **Never `innerHTML`**: nodes are made one by one (`createElement`, `createTextNode`). Why: the parser is the only
  door; a browser's HTML parser would bring the whole language.
- **Structure**: tags nest, at most `InlineHtmlMaxDepth` (16) deep: past it a tag is text (a label is a line, not a
  tree); what is left open closes at the end; a close ends the closest open of its name, and what opened inside it; a
  close with no open of its name is text, decided by a count per name, so a line is read in one pass (no scan of the
  stack per close). A malformed tag (`<b` without its `>`, `< b>`) is text.
- **Text**: character references are the characters they name (`decodeHtmlEntities`), after the tags are read, so
  `&lt;b&gt;` is text, never a tag; bidi controls and other characters stay as they are (a provider escapes the data it
  puts into its markup: security, text from data is text).
