# Util: the specification

`@molstar/core/util`: generic helpers (arrays, strings, numbers, assets, UTF-8). The code is the truth for how; this
file records the rules the code relies on, each with its reason.

| File        | What                                           |
| ----------- | ---------------------------------------------- |
| `assets.md` | the asset manager, its references and policies |

## Counts in words

- **Counts in words** (`formatCount(n, options?)`, `util/number.ts`, imported as `@molstar/core/util/number`):
  `{ style?: 'exact' | 'short'; of?: number; estimate?: boolean; locale?: string }`. Exact writes the locale's
  separators ("24,512"); short is `Intl.NumberFormat`'s compact notation, one fraction digit at most ("24.5K"); `of`
  gives "1,000 of 24,512" with both parts in the style; `estimate` prefixes "≈". A negative or non-finite count is
  written as `Intl` writes it. `en-US` by default, because the packages' words are English; an app passes its own
  locale. One `Intl.NumberFormat` per locale and style is cached, never one per call. Why in core: a tree, a table, a
  legend, a status line and the layers below the UI say counts alike, and a formatter per call allocates in a hot row.

## Lines of words

- **A lazy module that did not come** (`loadModule`, `GoneModuleError`, `util/load-module.ts`): the browser says the
  same of a network that failed and of a file a deploy took away, so the server is asked (`HEAD`): no such module is a
  `GoneModuleError`, "the page was updated since it was opened; reload it". Where nothing tells (a 403 or 405, another
  origin that lets no page ask, Safari, which names no address: the page's own is asked for, and answers) it is a
  `PerhapsGoneModuleError`, in the browser's words. Why: a retry never brings back a file that is gone, and a reload
  costs what the page holds, so it is the only way out offered only where it is one.
- **A text from data inside a line** (`util/line-of-words.ts`): `oneLine` strips controls and line ends and cuts,
  `nameInWords` quotes a name that reads as a sentence. Why: `describe()` and messages are read by a model line by line,
  so a file's title can neither begin a line of its own nor pass for the program's words.

## Areas in words

What a program has, as text to who asks (`describe({ can })` of Struct\* and Seq\*, and the reference):

- `util/areas-in-words.ts`: `Area` (a name, a sentence, its entries); `allInWords` (everything, under 16,000 letters:
  too long, the largest areas are told by names alone, then by the first names and a count; no area is dropped);
  `askedInWords` (an area, a thing by its name, else a search, else the nearest name and what brings it; under 4,000,
  what is left counted). Texts are given clean. An area that `yields` is told shorter first.
- **A search** reads 80 letters of the question, by the starts of words, a plural as the one, with `synonyms`; names and
  titles before the rest, what is run before what is a name; words that no line has together, each alone; 15 finds a
  word. Little words (the, it, show me) are not looked for; an entry's `words` find it and are not told; `b-factor` is
  `bfactor`. Of a verb and a thing (`remove the label`) only what has both in its name, title or `words` is one line's
  find, else the thing is told before the verb. What a word finds nowhere is named. One word near a name is that name.
  Why the bound: a question may be a pasted file.
- `util/commands-in-words.ts`: commands as areas, and `argumentWords`, how an argument is written, from the little it
  reads of `@molstar/ui`'s catalogue; what a value may be and the line to run, whole or none, are the caller's
  (`CommandWords`). Why in core: Seq\*, Struct\* and the reference say a command alike, and none of them is below the
  others.
- `version.ts` (`MOLSTAR_VERSION`) is written by `scripts/workspace/version.mjs`: every package has the one version.

## Bytes across realms

- **Bytes are told by their tag** (`ReadonlyUint8Array.is`, `util/type-helpers.ts`):
  `Object.prototype.toString.call(x) === '[object Uint8Array]'`, never `instanceof Uint8Array`. Why: a `Uint8Array` made
  in another realm (a window or an iframe, a `vm` context) fails `instanceof`, and a reader that takes
  `StringLike | ReadonlyUint8Array` would read its bytes as text. The tag is the same in every realm and is false for
  every other typed array (`Uint8ClampedArray` included), a `DataView` and an `ArrayBuffer`. Tests:
  `type-helpers.test.ts` (a `vm` realm, quick); `@molstar/io`'s `cif-realm.test.ts` (an iframe's realm in jsdom, quick).

## Wheel and pinch input

- **A wheel's pixel spin** (`WheelInput.pixelSpinX`/`pixelSpinY`, `normalizeWheel`, `util/input/input-observer.ts`): a
  pixel delta (`deltaMode` 0) over 100, the pixels of one notch where a browser sends both a pixel delta and a legacy
  `wheelDelta`; a line, page or legacy event's spin. `spinX`/`spinY` stay as they were: a pixel delta with no legacy
  `wheelDelta` is a whole notch (±1). Why both: a trackpad sends many small pixel deltas, which the spin rounds up to a
  notch each; a reader that wants a delta's size reads the pixel spin, and the spin's readers keep their behaviour.
  Tests: `input-observer.test.ts` (quick, jsdom).
- **A pinch's centre** (`PinchInput.centerX`/`centerY`): the middle of its two touches in the element's pixels, as `x`,
  `y` of every other input (under a pointer lock, the locked viewport's centre, as theirs); `centerPageX` and
  `centerPageY` stay in page pixels. Why: a reader that zooms or pans about the pinch works in the element's pixels and
  would otherwise subtract the element's offset itself. Tests: `input-observer.test.ts` (quick, jsdom).
- **A trackpad's pinch on the wheel** (`WheelInput.isPinch`, optional): a wheel event whose `ctrlKey` is set while no
  Control key is held, as Chrome, Firefox and Edge send a pinch. `modifiers` stay the held keys, so a pinch matches the
  bindings a plain wheel does (the trackball's zoom binds no modifier, and bindings match exactly). Why a flag, not the
  event's `ctrlKey` in `modifiers`: that would make a pinch match no zoom binding. A Control key pressed while the page
  had no focus reads as a pinch. Tests: `input-observer.test.ts` (quick, jsdom).

## Points in an element

- **The pointer is in the element's own px** (`clientToLocal`, `eventOffset`, `util/input/event-offset.ts`): the
  window's point from the corner of the element's box, over its shown scale on each axis (`shownScale`: the box over
  `offsetWidth`, `offsetHeight`), 1 where either is unknown and within a pixel (the layout size is rounded). So a CSS
  transform changes no local point; a rotation or a skew is not undone. `InputObserver`'s `x`, `y`, whether the pointer
  is inside, a drag's `dx`, `dy`, a pinch's `distance` and `delta` and the movements under a lock are in these px; a
  click slop stays in screen px (it is how steady a hand is). Why: the element's size (`width`, `clientWidth`) is its
  own, so a pick in an element shown at half size landed at half the distance from its corner. Tests:
  `shown-scale.test.ts` (quick, jsdom).

## Presses

- **A press drags only once it can no longer be a click** (`isClickMove`, `click-slop`): until then no `drag` is
  emitted; the first (`isStart`) has where the pointer is and its `dx`, `dy` since the press. A press that went past the
  slop and came back is a drag still. Why: a click that slips a pixel or two turned the camera.
- **A click says when its press ended** (`ClickInput.time`, `performance.now()`) and whether it was a `touch`. Why: a
  click heard late (a slow first click's work before it) is still a double click by its own time.

## Keys held and let go

- **A key pressed with the focus on a container of the element is heard** (`KeyInput.around`), as one on the body or the
  element is: not a field's or another element's, nor one the container took (`defaultPrevented`). Why: a click on a
  canvas focuses the focusable element around it, and the camera's keys went silent. `around` lets a reader whose
  container hands it its keys too pass over them.
- **A key heard pressed is heard let go wherever it is let go** (`InputObserver.keyUp`, `util/input/input-observer.ts`):
  the observer keeps the keys its `keyDown` reported, by `code`; a keyup for a held `code` reaches `keyUp` from any
  target and wherever the pointer is (its `key` as the keyup says: Shift may have changed it), and lets the key go. A
  keyup for a key not held keeps the keydown's rule (on the body or the element, the pointer inside). The window's blur
  emits a `keyUp` for every held key (the `key` it was pressed as, no modifiers, the last position, `preventDefault` a
  no-op) and lets them go. Why: a reader moves while a key is down (the trackball's keys) and stops on its keyup; a key
  pressed on the page and let go in a field that took the focus meanwhile (a search box a shortcut opened, its first
  letters typed at once), or while the window had no focus, would leave the move running, and no reader can tell after
  the fact which keys the observer holds. Tests: `input-observer.test.ts` (quick, jsdom).
