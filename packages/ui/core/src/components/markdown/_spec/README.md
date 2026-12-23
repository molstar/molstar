# Markdown: the specification

`components/markdown`: `Markdown` (`markdown.ts`), a description's several lines. The rules the code relies on and why.

## 1. Markdown

A small, safe renderer for descriptions: no HTML is parsed, everything becomes DOM nodes; links go to the host or
`onLink`; images load from `data:` and the page's origin only unless the host resolves them or opts in (`remoteImages`).
Its doc comment lists what it reads.

- **Button links**: `[[label]](href)` (a story format's form) is the link of `[label](href)` with a button's surface
  (`.button`); the host and `onLink` get the same `href`. Why: the stories' descriptions write their command buttons
  this way, and a link that reads as literal text runs nothing.
- **Destinations** hold balanced parentheses, four deep (CommonMark's rule, bounded): a story's MolScript query link is
  encoded with `encodeURIComponent`, which leaves `(` and `)`.

## 2. Links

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

## 3. Images

- **`maxImageHeight`** (px): an image at most that high at its aspect (`--md-image-max`); a click or Enter shows it
  whole (`aria-expanded`), again bounds it. Why: a description in a narrow card stays readable; the whole picture is one
  press away.
