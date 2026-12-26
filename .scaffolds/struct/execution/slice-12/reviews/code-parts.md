# Code review: parts, the page's controls, the canvas, the examples (2026-12-24)

By a fresh reader, on the uncommitted work; small tests over 1CBS, no real browser. Sound: two viewers on a page and their
disposal, `createStructCanvas`, where a loading page opens, refusal of unknown parts, addresses judged by the read policy.

| # | Failure | State |
|---|---|---|
| 1 | A host's `when` that throws empties Scene or stops a menu | fixed |
| 2 | `panel-width` opens a closed panel | fixed |
| 3 | A button with the host's own `run` goes with the built-in's target; a `command` override is ignored | fixed |
| 4 | `after`, `before` an extension's part is not honoured | fixed |
| 5 | An unknown field of the `viewerSpec` itself is accepted | fixed |
| 6 | Colors that are not valid pass, from the URL too | fixed |
| 7 | Host methods resolve having done nothing | fixed |
| 8 | An attribute changed later with a bad value says nothing | fixed |
| 9 | The selection bar's label ignores an override; its `when` is read once | fixed |

API changed with it, before anyone builds on it: `setPanel({ panel, width })`; `setTheme` is the page's, not kept; parts' callbacks get the
views' host; internals off the root entry; one name each for loading and for the background; `kinds` typed.

State: fixed; the second check found seven in full, and new cases of two causes, so each gets one design in the viewer's spec, not patches:

1. What an app passes is checked in some places only: one description of all of it, one check, a sweep over every field.
2. A page's color is followed by guesses: every string our parser cannot read is the page's, read again on any change around the element.

Both built and read: they hold, four small changes first, then MOUNT. The canvas entry is at its bound (1,059.6 of 1,060 kB): raised when the next addition needs it.
