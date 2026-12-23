# Input: the specification

`packages/ui/core/src/input/`: what the person's last input was, for every part that answers a pointer or a focus. Code
comments cite its sections (`input §1`). What a key runs is the commands' (commands §6).

## 1. The last input

`inputRest(document?)`, called in a scope, answers for that document while the scope is active:

- **`moved`**: whether the pointer event in hand came of the pointer's own move. A browser sends `pointerover` and
  `pointerenter`, and some a `pointermove`, when a thing appears, goes or scrolls under a pointer at rest: an event at
  the place the pointer already was is the page's. Where the pointer was is unknown until the first event heard, so an
  `over` that comes first counts as the page's, and the move right after it as a move. A touch has no rest (always
  moved) and does not say where the mouse is.
- **`over(el, fn)`**, from `el`'s `pointerover` or `pointerenter`: `fn` runs now when the pointer moved there, else at
  its first move over `el`; never once it is pressed or goes elsewhere first. One wait a user, a new one in its place.
- **`lastKey`**: the key pressed last, not a modifier alone; none once a pointer was pressed. How a focus got where it
  is: a text field matches `:focus-visible` whoever focused it.

**Nothing opens under a pointer that did not move**: a toolbar's menu (styles §4.1), a menu's submenu and preview
(context-menu §2), a tip (shell §3.5) and a message's hold (status §2) ask it. Why: a menu a run closed opened again,
and a message that came under the pointer never went.

**In a shadow root** a `pointerover` between two of its elements stays there, unheard by the document; every
`pointermove` is heard. So each open root the pointer goes into is listened to for `pointerover`, and an event heard
twice is judged once. A closed root shows no path: what is in it is judged by the moves alone.

One set of listeners a document, at its capture (what a part's own listener asks is known by then), passive, taken off
with the last user gone or paused. Why shared: a page holds a toolbar, a tip layer and a status line a viewer, and every
pointer move comes here.
