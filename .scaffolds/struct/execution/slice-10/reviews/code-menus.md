# Code review: the canvas's menus and the mode (2026-12-24)

By a fresh reader, on the uncommitted work, in jsdom and headless Chrome. Sound: menus act on what was pointed at, in the right copy; touch; page fields; 4V6X
opens in 3 to 8 ms.

| # | Failure | By |
|---|---|---|
| 1 | Copy address empties the clipboard (older than this branch) | an address for an exact pick |
| 2 | A stray click says "The camera is already there" | the gesture exempt, not the command |
| 3 | S switches the mode and moves the camera back | v5's W A S D stay; the mode gets another key |
| 4 | An older press's menu replaces a newer one | the last press wins |
| 5 | A Focus row that does nothing without the focus feature | one rule for all rows |
| 6 | A canvas alone has no menu, though the spec says so | a way to attach them |
| 7 | By reading: a click without a pointerdown is lost after a held press | – |

Decided with it: what a menu is about stays highlighted while it is open; a short title. Fixed 2026-12-25 (the mode's key is V: M is Measure's); being read a second time.
R and F stay Reset and Focus; v5's camera up and down move to PageUp and PageDown in Struct\* only.

Second read (2026-12-25): the seven hold. Left, taken with FOCUS: a press that closes a menu does nothing else; a menu closes when what it is about goes; `component.add` on a
structure that went is refused.
