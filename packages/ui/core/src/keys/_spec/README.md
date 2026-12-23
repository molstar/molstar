# Keys: the specification

`packages/ui/core/src/keys/`: the names of keys and chords, for every part that shows a key or listens for one.
DOM-free: an event is anything with the fields read (`KeyEventLike`). Code comments cite its sections (`keys §1`). What
an app's keys run is the keymap's (commands §6).

## 1. Chords

Written once with `mod` (⌘ on macOS, Ctrl elsewhere); `chordKeys` (one cap per `kbd`) and `formatChord` show them per
platform, `chordId` compares them (a symbol's Shift is part of it). **The platform** is `KeyPlatform.mac`, detected once
from the browser by core's `isApplePlatform` (false outside a browser) and settable by a host (tests, a forced
platform); every default `mac` reads it. Why: one detection for the whole UI, in core with the other browser checks.
`ariaKeyShortcut` writes a chord in `aria-keyshortcuts`' syntax (`Meta+Z` on macOS, `Control+Z` elsewhere; the plus key
`Plus`, as `+` separates keys: `Control+Plus`). `keysLook` gives both of a control's key, a chord or written once
(`mod+E`, `Alt+↑`, `Esc`): what an action's key is shown and said by (action §1). `keyShortcutOf` reads a key hint as
shown (`⇧⌘Z`, `Ctrl+Shift+Z`) back in that syntax, undefined for text that is no chord with a modifier: a caption that
is a key becomes its button's shortcut, drawn as a hint, its name the action's (styles §10, a name holds the visible
words). `parseChord(id)` is `chordId`'s inverse (`mod+shift+z`, `mod++`): an app storing keys by id reads them back with
it. Why public: two apps had copies.

**A combination reads left to right in every page**: its caps, a `kbd`'s text, a key drawn as a caption's hint and a
combination in a tip's words (`tooltip.ts` finds it as `formatChord` writes it and puts Unicode's isolate marks around
it) are isolated, left to right; the rows around them mirror, a menu's key at its row's end. Why: it is the order the
keys are pressed in, and its symbols have no direction of their own, so `⌥←` in a page right to left would stand as
`←⌥`.

## 2. Keys of the platform

- **What a text field keeps** (`typesText`, `isFieldChord`, `editsText`, `fieldKeepsChord`): the rule is commands
  §6.1's; it is here so a list and a menu read it without the commands.
- **The menu's key** (`isMenuKey`): the menu key, or Shift+F10 with no other modifier. Every part that opens a menu of
  what has the focus asks it. Why: Shift+F10 with Ctrl, Alt or ⌘ is an app's own chord.
