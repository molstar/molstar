# Text: the specification

`packages/ui/core/src/text/`: how a search fits a text, and how a name reads as a label. A base with no imports: a menu,
a form, a list and a model each read it alone. Code comments cite its sections (`text §1`).

| File        | What                                                                                                                                       |
| ----------- | ------------------------------------------------------------------------------------------------------------------------------------------ |
| `match.ts`  | `fitOf`, `compareFits`, `isExact`, `withoutScattered`, `rankBy`, `matchPositions` (§1); `searchRest`, `searchTakes` (§1, A search's words) |
| `labels.ts` | `nameToLabel`, `addLabelWords`, `LabelWords` (§2)                                                                                          |

## 1. Matching

- **Ranking is in tiers**: the letters of the query in order, by how well its words fit: whole words, then words'
  starts, then letters together, then scattered ones (the worst word says); within a tier a start, a word's start and
  letters side by side score more; the text itself is over all, and those that fit alike keep the order they were given
  in. Why tiers: a letter score alone put a title with the letters here and there over one with the word; why that
  order: it is the author's (the common ones first), and a list that sorts by length or name undoes it.
- **Scattered letters only when nothing fits better** (`withoutScattered`; "cartoon" in "Clear the connection"). Why:
  after a true match they are noise, alone they may be a slip of the hand.
- **A fit is compared, never added up** (`TextFit`: `tier`, `score`; `compareFits`: tier, then score). Why: one number
  for both, less a share for the length, let a long text fall out of its tier.
- **The marks are the rank's** (`matchPositions`): the letters it ranked by. Why: a mark elsewhere says another reason.
- **A search's words** (`searchTakes`, `searchRest`): every word somewhere, in any order and case; on a path (a group, a
  nested group, a row) each level takes the words it holds and passes the rest down. Why one rule: what finds a setting
  finds a key.

## 2. Labels

- **Labels in sentence case**: a param's label without its own is its name's words, the first capitalized, initialisms
  in capitals, names spelled their own way (`nameToLabel`, `text/labels.ts`: "Pixel scale", "XR", "Target FPS", "Hi-Z").
  Why: title case reads as a heading on every row, and a name's raw form ("Xr") is no word.
- **The rule's words are the web's and drawing's** (`ui`, `id`, `url`, `fps`, `gpu`, `rgb`, `png`, `svg`, `2d`, `3d`,
  WebGL, WebGPU, XR, and graphics' `ssao`, `wboit`, `dpoit`, `lod`, Hi-Z: the library under every app draws with them);
  a domain's come from its app, `addLabelWords({ initialisms, spelled })`, once at its composition (a word added twice
  kept once; the call returns what removes the words it added, for a test that adds its own). Why: `nameToLabel` runs in
  the forms, the params rows and the command sentences; a word passed to each would be missed once, and a domain's
  capitals in the package would be another app's to carry.
- Tabular figures wherever numbers stack (`.msui-num`).
