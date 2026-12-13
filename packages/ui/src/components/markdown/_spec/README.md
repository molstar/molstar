# Markdown and inline HTML: the specification

`components/markdown`: `Markdown` (`markdown.ts`), a description's several lines; `inlineHtml` and `InlineHtml`
(`inline-html.ts`), a label line in `html`. The rules the code relies on and why.

## 1. Markdown

A small, safe renderer for descriptions: no HTML is parsed, everything becomes DOM nodes; links go to the host or
`onLink`; images load from `data:` and the page's origin only unless the host resolves them or opts in (`remoteImages`).
Its doc comment lists what it reads.

- **Button links**: `[[label]](href)` (a story format's form) is the link of `[label](href)` with a button's surface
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

## 3. Links

- **A host's link** (`host.link(href)` returns a handler): a click (Enter on the link is one) runs `click`; the
  pointer's enter and leave, and the focus's (focus, blur), run `enter` and `leave`, each once however it goes (the
  pointer and the focus together are one enter), and a link removed while entered gets its `leave`. Why: a keyboard
  reader gets the highlight a pointer gets (a story's "the layer" lights it on focus).
- **On touch** a tap is `click` only (a touch's pointer enter and leave are ignored); a handler marked `hoverOnly` (a
  highlight, nothing on a click) gets `enter` on a tap and `leave` at the next press elsewhere. Why: a tap has no hover,
  and a highlight-only link would otherwise do nothing.
- **A link that runs nothing here** (`host.link` returns `{ state, reason }`): `inert` (it names nothing in this
  document: a step that is not there) or `blocked` (refused: not safe for a link, unknown); its text muted, focusable,
  its reason the tooltip (`data-tip`) and `aria-description`; no `href`, no handler. Why: the reader sees where a link
  was and why it does nothing, instead of a link that silently fails.

## 4. Images

- **`maxImageHeight`** (px): an image at most that high at its aspect (`--md-image-max`); a click or Enter shows it
  whole (`aria-expanded`), again bounds it. Why: a description in a narrow card stays readable; the whole picture is one
  press away.
