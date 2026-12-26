# Markdown: the specification

`components/markdown`: `Markdown` (`markdown.ts`), a description's several lines. The rules the code relies on and why.

## 1. Markdown

A small, safe renderer for descriptions: no HTML is parsed, everything becomes DOM nodes; links go to the host or
`onLink`; images load from `data:` and the page's origin only unless the host resolves them or opts in (`remoteImages`).
Its doc comment lists what it reads.

- **A paragraph is one text**: its lines are joined before emphasis, code and links are read; a line that ends in two
  spaces or a backslash breaks (`<br>`). A star beside a space is a star. Why: a caption's emphasis goes on over its
  lines, as in every other reader of Markdown.
- **Read in a time as its length**: a text may be anyone's and a megabyte long. A line is read by comparisons, its marks
  in one pass (`marks.ts`: each next `*`, `` ` `` and `]` looked for once, a destination ended by its depth and kept for
  every `[` before it), and a table's short rows are filled up to 10,000 cells, one cell past them. No pattern that can
  go back over a run (`\s+$`, ` {2,}$`): 40,000 spaces inside a line took a second.
- **Sizes** (`size`): `sm` the UI's 12/16, `md` 14/20, `lg` 16/24 with its headings, `###` too, at 20/28: a page made
  for reading, where the sections of a text are its headings, not the page's own. Its links are underlined at rest (a
  button link and a muted one not): in reading text, color alone does not tell a link.

- **Button links**: `[[label]](href)` (a story format's form) is the link of `[label](href)` with a button's surface
  (`.button`); the host and `onLink` get the same `href`. Why: the stories' descriptions write their command buttons
  this way, and a link that reads as literal text runs nothing.
- **Destinations** hold balanced parentheses, four deep (CommonMark's rule, bounded): a story's MolScript query link is
  encoded with `encodeURIComponent`, which leaves `(` and `)`.

- **An address on the web written as it is** (`https://…`, `http://…`, also in `<…>`) is a link to itself, as GitHub's
  Markdown reads it: not in code, a link's words or a word; the punctuation, the bracket and the character reference
  after it belong to the sentence. Why: a list of references is written so.

## 2. Links

- **A link on the web** opens a new tab, `noopener noreferrer`; its whole address is its tooltip where its words are
  others. Why: the words may name another place than the address.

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

- **A link's answer may be a state**: drawn by what it is now, its element replaced only when the answer is another (its
  focus kept). Why: a text is told before the scene its links name is there, and a link is not muted for that.

## 3. Images

- **An image may be a link's words** (`[![alt](src)](href)`): a press is the link's, so it is no button of its own; not
  shown, its words are the link's. Why: stories make their pictures links to what they show.
- **An image tells its server nothing of the page** (`referrerPolicy: no-referrer`) and is asked for as it comes into
  view (`loading: lazy`). Why: the text may be anyone's.
- **A host's image** (`host.image`): a promise's is hidden until its address is there; one the host reads itself
  (`{ read(signal) }`) is asked for once, within half a view of being seen, its place kept meanwhile, and ended with its
  text. Why: a text may name hundreds, and `loading: lazy` comes after a host's own read.
- **An image not shown** is a link to it, its tooltip the host it leads to and why (the error's message); one with no
  address on the web is its words, muted, with the same tooltip. Why: the reader sees that there is a picture; its words
  may name another place than its address.
- **`maxImageHeight`** (px): an image at most that high at its aspect (`--md-image-max`); a click or Enter shows it
  whole (`aria-expanded`), again bounds it. Why: a description in a narrow card stays readable; the whole picture is one
  press away.
